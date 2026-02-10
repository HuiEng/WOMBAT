#include <random>
#include <regex>
#include <boost/algorithm/string/classification.hpp>
#include <boost/algorithm/string/split.hpp>
#include "tree_main_cmdline.hpp"
#include "sec_tree.hpp"
#include "cluster.hpp"
#include "similarity2.hpp"
// #include "stats.hpp"
// typedef sec_tree tree_type;
using namespace std;
static tree_main_cmdline args; // Command line switches and arguments

void calcSecScore(seq_type a, seq_type b, size_t signatureSize)
{
    double match = 0;

    // size_t best_c = 0;
    // int best_w = -1;
    // // treat tail subseq as mismatch
    // for (int w = 0; w < min(a.size(), b.size()); w++)
    // {
    //     size_t c = calcSingleInter(a[0], b[w]);
    //     if (c >best_c)
    //     {
    //         best_c = c;
    //         best_w = w;
    //     }
    // }
    // int w = 0;
    // fprintf(stderr, "<%zu,%zu>\n", calcSingleInter(a[w], b[w]), calcSingleUnion(a[w], b[w]));
    // fprintf(stderr, "best_c %zu,", best_c);
    // fprintf(stderr, "best_w %d\n,", best_w);

    double match_r = 0;
    size_t winNum = min(a.size(), b.size());
    for (int w = 0; w < winNum; w++)
    {
        size_t c = calcSingleInter(a[w], b[w], signatureSize);
        if (c >= minimiser_match_threshold)
        {
            match++;
        }
        else if (c > 0)
        {
            if (c == calcSingleUnion(a[w], b[w], signatureSize))
            {
                match++;
            }
        }

        if (calcSingleInter(a[w], b[winNum - 1 - w], signatureSize) >= minimiser_match_threshold)
        {
            match_r++;
        }
    }

    double score = match / winNum;
    double score_r = match_r / winNum;
    fprintf(stderr, "%.4f,%.4f\n", score, score_r);

    // fprintf(stderr, "%.4f\n", score);

    //     // size_t i = 0;
    //     // size_t u = 0;
    //     // for (int w = 0; w < min(a.size(), b.size()); w++){
    //     //     i += calcSingleInter(a[w], b[w]);
    //     //     // u += calcSingleUnion(a[w], b[w]);
    //     //     u += calcSingleUnion(a[w], b[w]);
    //     // }
    //     // fprintf(stderr, "%zu,%zu,%.4f\n", i, u, i*1.0/u);
}

pair<int, int> testStartWrap(seq_type a, seq_type b, size_t signatureSize)
{
    for (int x = 0; x < a.size() / 2; x++)
    {
        for (int y = 1; y < b.size() / 2; y += 10)
        {
            size_t flag = 1;
            for (int z = 0; z < 5; z++)
            {
                double u = calcSingleUnion(a[x + z], b[y + z], signatureSize);
                double JS = calcSingleInter(a[x + z], b[y + z], signatureSize) / u;
                // fprintf(stderr, "--- %zu, %zu, %.4f\n", x + z, y + z, JS);
                if (JS > split_threshold)
                {
                    flag++;
                    if (flag > 5)
                    {
                        return {x, y};
                    }
                }
            }
        }
    }

    return {-1, -1};
}

pair<int, int> testStart(seq_type a, seq_type b, size_t signatureSize)
{
    size_t winNum = min(a.size(), b.size());
    winNum = min((size_t)10, winNum);
    size_t flag = 1;

    for (int y = 0; y < winNum; y++)
    {
        double u = calcSingleUnion(a[y], b[y], signatureSize);
        double JS = calcSingleInter(a[y], b[y], signatureSize) / u;
        if (JS > split_threshold)
        {
            flag++;
        }
    }
    if (flag > 5)
    {
        return {0, 0};
    }

    int i = 0, j = 0;
    std::tie(i, j) = testStartWrap(a, b, signatureSize);

    // try the other way round
    if (i == -1)
    {
        std::tie(j, i) = testStartWrap(b, a, signatureSize);
    }
    return {i, j};
}

pair<double, double> testANI(seq_type s1, seq_type s2, size_t signatureSize)
{
    double similarity = calcJaccardGlobal(s1, s2, signatureSize);
    if (similarity < split_threshold)
    {
        return {0, similarity};
    }

    seq_type a;
    seq_type b;

    // if (s1.size() > s2.size())
    {
        a = s1;
        b = s2;
    }
    // else
    // {
    //     a = s2;
    //     b = s1;
    // }

    size_t aSize = a.size(), bSize = b.size();
    size_t winNum = min(aSize, bSize);
    size_t maxWinNum = max(aSize, bSize);
    if (winNum == 0)
    {
        return {0, 0};
    }

    size_t maxMismatch = winNum * (1 - split_threshold);

    vector<size_t> loc = {0, winNum / 4, winNum / 2};
    double maxScore = 0, maxCoverage = 0;
    // fprintf(stderr, ">>> %zu, %zu\n", aSize, bSize);
    // for (int m : loc)
    for (int m = 0; m < bSize / 2; m += 3)
    {

        vector<double> scores(aSize);
        vector<double> coverages(aSize);
#pragma omp parallel for
        for (int n = 0; n < aSize; n += 100)
        {
            int i = n, j = m;
            size_t match = 0, mismatch = 0;
            double JS_sum = 0;
            while (i < aSize && j < bSize)
            {
                double u = calcSingleUnion(a[i], b[j], signatureSize);
                double JS = calcSingleInter(a[i], b[j], signatureSize) / u;
                if (JS > split_threshold)
                {
                    match++;
                    JS_sum += JS;
                }
                else
                {
                    mismatch++;
                    if (mismatch > maxMismatch)
                    {
                        // return {0, similarity};
                        scores[n] = 0;
                        break;
                    }
                }
                i++;
                j++;
            }
            double score = 0;
            double coverage = match * 1.0 / winNum;
            if (coverage > 0.4)
            {
                score = JS_sum / match;
            }

            // fprintf(stderr, "--- %d, %d, %.2f\n", n, m, score);
            scores[n] = score;
            coverages[n] = coverage;
        }
        size_t pos = distance(scores.begin(), max_element(scores.begin(), scores.end()));
        double score = scores[pos];
        double coverage = coverages[pos];

        // if (score > 0)
        // {
        //     fprintf(stderr, "*** %zu, %zu, %.4f, %.4f\n", pos, m, score, coverage);
        // }

        if (score >= 0.8)
        {
            return {coverage, score};
        }

        if (score > maxScore)
        {
            maxScore = score;
            maxCoverage = coverage;
        }
    }
    return {maxCoverage, maxScore};
}

size_t compareSeqs(vector<seq_type> &seqs, size_t signatureSize)
{
    size_t seqCount = seqs.size();

    if (signatureSize == 0)
    {
        fprintf(stderr, "Something is wrong with the input data, please generate signature with diff params\n");
        return 0;
    }
    fprintf(stderr, "Loaded %zu seqs, signatureSize %zu...min JS %.2f\n", seqCount, signatureSize, split_threshold);

    for (size_t i = 1; i < seqCount; i++)
    {
        fprintf(stderr, "%zu,", i);
        fprintf(stderr, "%.4f\n", calcSimilarity(seqs[0], seqs[i], signatureSize, calcMethod));

        // fprintf(stderr, "%.4f\n", testANI(seqs[0], seqs[i], signatureSize));

        // seq_type x = getMinimiseSet(seqs[0], signatureSize);
        // seq_type y = getMinimiseSet(seqs[i], signatureSize);
        // // return calcInter(x, y, signatureSize) * 1.0 / calcUnion(x, y, signatureSize);
        // fprintf(stderr, "%zu, %zu\n", countSetBits(x, signatureSize), countSetBits(y, signatureSize));

        // //   calcSecScore(seqs[0],seqs[i]);
        // // fprintf(stderr, "%.4f\n", calcSimilarity(seqs[0], seqs[i], signatureSize, calcMethod));

        // double coverage = 0, score = 0;
        // std::tie(coverage, score) = calcANI(seqs[0], seqs[i], signatureSize);
        // fprintf(stderr, "%.4f, %.4f\n", coverage, score);
    }

    return 1;
}

size_t compareSeqs_ordered(vector<seq_type> &seqs, size_t signatureSize, vector<size_t> orders)
{
    size_t seqCount = seqs.size();

    if (signatureSize == 0)
    {
        fprintf(stderr, "Something is wrong with the input data, please generate signature with diff params\n");
        return 0;
    }
    // fprintf(stderr, "Loaded %zu seqs, signatureSize %zu...min JS %.2f\n", seqCount, signatureSize, split_threshold);
    fprintf(stderr, "Loaded %zu seqs, signatureSize %zu...reference size %zu\n", seqCount, signatureSize, orders.size());

    for (size_t i : orders)
    {
        fprintf(stderr, "%zu,", i);
        //   calcSecScore(seqs[0],seqs[i]);
        fprintf(stderr, "%.4f\n", calcSimilarity(seqs[orders[0]], seqs[i], signatureSize, calcMethod));

        // seq_type x = getMinimiseSet(seqs[orders[0]], signatureSize);
        // seq_type y = getMinimiseSet(seqs[i], signatureSize);
        // // return calcInter(x, y, signatureSize) * 1.0 / calcUnion(x, y, signatureSize);
        // fprintf(stderr, "%zu, %zu\n", countSetBits(x, signatureSize), countSetBits(y, signatureSize));

        // double coverage = 0, score = 0;
        // std::tie(coverage, score) = calcANI(seqs[orders[0]], seqs[i], signatureSize);
        // fprintf(stderr, "%.4f, %.4f\n", coverage, score);
    }

    return 1;
}

// only read first seq of each file in the list
vector<vector<vector<cell_type> > > readListPartitionBF_first(const string listFile, size_t &signatureSize)
{

    vector<vector<vector<cell_type> > > seqs;
    vector<vector<cell_type> > tseq; // list of BFs for a seq

    // Create a text string, which is used to output the text file
    string file_path;
    unsigned long long int length;

    // Read from the text file
    ifstream listStream(listFile);

    // Use a while loop together with the getline() function to read the file line by line
    while (getline(listStream, file_path))
    {
        ifstream rfSize(file_path, ios::binary | ios::ate);
        if (!rfSize.is_open())
        {
            fprintf(stderr, "Invalid File %s. Please try again\n", file_path.c_str());
            exit(0);
        }
        if (rfSize.tellg() > max_fileSize)
        {
            fprintf(stderr, "File too big, please read in batches\n");
            return seqs;
        }
        ifstream rf(file_path, ios::out | ios::binary);

        unsigned long long int length;
        if (rf)
            rf.read(reinterpret_cast<char *>(&length), sizeof(unsigned long long int));
        signatureSize = length;

        //? 1 window
        // cout << "length: " << length << "\n";
        vector<cell_type> bf(length);
        cell_type temp = 0;
        size_t i = 0;

        try
        {

            while (rf)
            {
                rf.read((char *)&bf[i], sizeof(cell_type));
                i++;
                if (i == length)
                {
                    if (isEmpty(bf))
                    {
                        seqs.push_back(tseq);
                        tseq.clear();
                        break;
                    }
                    else
                    {
                        tseq.push_back(bf);
                    }
                    fill(bf.begin(), bf.end(), 0);
                    i = 0;
                }
            }
        }
        catch (const std::exception &e) // caught by reference to base
        {
            std::cout << " a standard exception was caught, with message '"
                      << e.what() << "'\n";
            seqs.clear();
        }
        rf.close();
    }

    // Close the file
    listStream.close();
    return seqs;
}

void rewriteSigs(const string listFile)
{
    size_t signatureSize = 0;
    vector<vector<vector<cell_type> > > seqs = readListPartitionBF_first(listFile, signatureSize);

    size_t seqCount = seqs.size();
    fprintf(stderr, "Loaded %zu seqs...signatureSize %zu\n", seqCount, signatureSize);

    string outputPath = "output.bin";
    if (args.topology_out_given)
    {
        outputPath = args.topology_out_arg;
    }
    ofstream wf(outputPath.c_str(), ios::out | ios::binary);
    writeInt(wf, signatureSize);

    vector<cell_type> bf(signatureSize);
    fill(bf.begin(), bf.end(), 0);

    for (auto seq : seqs)
    {
        for (auto window : seq)
        {
            wf.write((char *)&window, signatureSize);
        }
        wf.write((char *)&bf[0], signatureSize);
    }

    wf.close();
    fprintf(stderr, "output %zu seqs to %s\n", seqCount, outputPath.c_str());

    // // verify
    // vector<cell_type> temp;
    // signatureSize = readSignatures(outputPath, temp);
    // signatureWidth = signatureSize * sizeof(cell_type);
    // seqCount = seqs.size() / signatureSize;
    // fprintf(stderr, "Loaded %zu temp seqs...signatureSize %zu\n", seqCount, signatureSize);

    // for (size_t n = 0; n < args.sizeCap_arg; n++)
    // {
    //     fprintf(stderr, "%zu,%.2f\n", n, calcSimilarity(&seqs[n * signatureSize], &temp[n * signatureSize], signatureSize));
    // }
}

// -i inputsigs, -q order.list, -w outputsigs
template <typename cmdline_type>
static void reorderedSigs(cmdline_type args)
{
    size_t signatureSize = 0;
    vector<seq_type> seqs = readPartitionBF(args.input_arg, signatureSize);

    size_t seqCount = seqs.size();
    fprintf(stderr, "Loaded %zu seqs...signatureSize %zu\n", seqCount, signatureSize);

    string outputPath = "output.bin";
    if (args.topology_out_given)
    {
        outputPath = args.topology_out_arg;
    }
    ofstream wf(outputPath.c_str(), ios::out | ios::binary);
    writeInt(wf, signatureSize);

    vector<cell_type> bf(signatureSize);
    fill(bf.begin(), bf.end(), 0);

    const string listFile = args.topology_in_arg;
    string line;
    size_t i = 0, n = 0;
    ifstream listStream(listFile);
    while (getline(listStream, line))
    {
        sscanf(line.c_str(), "%zu", &i);
        for (auto window : seqs[i])
        {
            wf.write((char *)&window[0], signatureSize);
        }
        wf.write((char *)&bf[0], signatureSize);
        n++;
    }

    wf.close();
    fprintf(stderr, "output %zu seqs to %s\n", n, outputPath.c_str());
}

template <typename cmdline_type>
static void sortWindow(cmdline_type args)
{
    size_t signatureSize = 0;
    vector<seq_type> seqs = readPartitionBF(args.input_arg, signatureSize);

    size_t seqCount = seqs.size();
    fprintf(stderr, "Loaded %zu seqs...signatureSize %zu\n", seqCount, signatureSize);
    // fprintf(stderr, "Checking seq %zu \ncalcMethod %zu\n", seqID, calcMethod);

    // auto target = seqs[seqID];
    // sort(target.begin(), target.end());
    // double similarity = calcSimilarity(seqs[seqID],target,signatureSize,calcMethod);

    // fprintf(stderr, "sim %.4f \n", similarity);

    string outputPath = "output.bin";
    if (args.topology_out_given)
    {
        outputPath = args.topology_out_arg;
    }
    ofstream wf(outputPath.c_str(), ios::out | ios::binary);
    writeInt(wf, signatureSize);

    vector<cell_type> bf(signatureSize);
    fill(bf.begin(), bf.end(), 0);

    for (auto seq : seqs)
    {
        auto target = seq;
        sort(target.begin(), target.end());
        for (auto window : seq)
        {
            wf.write((char *)&window, signatureSize);
        }
        wf.write((char *)&bf[0], signatureSize);
    }
    wf.close();
    fprintf(stderr, "output to %s\n", outputPath.c_str());
}

inline void readSecSigs(vector<seq_type> &seqs, size_t &signatureSize, size_t method)
{
    string inputFile = args.input_arg;

    if (args.multiple_arg)
    {
        seqs = readListPartitionBF(inputFile, signatureSize);
    }
    else
    {
        seqs = readPartitionBF(inputFile, signatureSize);
    }
    size_t seqCount = seqs.size();

    if (cap == 0)
    {
        cap = seqCount;
    }

    calcMethod = method;
    sec_method_print(calcMethod);
    fprintf(stderr, "Loaded %zu seqs, signatureSize %zu...\n", seqCount, signatureSize);
}

sec_tree readSecondaryTree(bool loadNodes = true)
{
    vector<seq_type> seqs;
    size_t signatureSize = 0;
    readSecSigs(seqs, signatureSize, args.method_arg);

    sec_tree tree(partree_capacity, signatureSize, seqs);
    tree.resizeMeans();
    readTree(tree_meta.inputTreePath, tree);
    if (loadNodes)
    {
        size_t leaves = loadSeqIDs(tree_meta.inputTreePath, tree);
        fprintf(stderr, "Loaded %zu leaves (& ambis)\n", leaves);
    }
    return tree;
}

stats getThreshold(vector<seq_type> seqs, size_t signatureSize)
{
    size_t seqCount = seqs.size();
    vector<stats> allStats;
    for (size_t r = 0; r < runs; r++)
    {
        vector<size_t> indices = getIndices(seqCount);
        vector<double> data;

        for (size_t i = 0; i < max_seqCount; i++)
        {
            for (size_t j = i + 1; j < max_seqCount; j++)
            {
                double sim = calcSimilarity(seqs[indices[i]], seqs[indices[j]], signatureSize, calcMethod) * 100.0;
                data.push_back(sim);
                // fprintf(stderr, "%zu,%zu,%.4f\n", i, j, sim);
            }
        }
        allStats.push_back(summarise(data));
    }
    stats ans = findStatMeans(allStats);
    ans.printStats();
    return ans;
}

int test_sec_main(int argc, char *argv[])
{
    fprintf(stderr, "Select test method with -m (and corresponding params):\n");
    fprintf(stderr, "(0) rewriteSigs [-i inputList] [-t output.bin]\n");
    fprintf(stderr, "(1) compareSeqs [-Z calcMethod]\n");
    fprintf(stderr, "(2) reorderedSigs [-i inputFile] [-q listFile] [-w output.bin]\n");
    fprintf(stderr, "(3) testNode [-i inputFile] [-q input tree] [-Z calcMethod]\n");
    fprintf(stderr, "(4) testTree [-i inputFile] [-q input tree] [-Z calcMethod]\n");
    fprintf(stderr, "(5) sortWindow [-i inputFile] [-Z seqID]\n");
    fprintf(stderr, "(6) getThreshold [-i inputFile] [-Z calcMethod] [-I runs(default 10)]\n");
    fprintf(stderr, "(7) printTreeMean\n");
    fprintf(stderr, "(8) getAllSim [-i inputFile] [-q ground truth cluster]\n");

    args.parse(argc, argv);
    ios::sync_with_stdio(false); // No sync with stdio -> faster

    if (!args.method_given)
    {
        fprintf(stderr, "ERROR: no method selected. Please try again\n");
        exit(1);
    }

    size_t method = args.method_arg;
    fprintf(stderr, "* selected %zu\n", method);

    if (method == 0)
    {
        fprintf(stderr, "rewriteSigs ");
        rewriteSigs(args.input_arg);
    }
    else if (method == 1)
    {
        if (!args.split_threshold_given)
        {
            args.split_threshold_given = true;
            args.split_threshold_arg = 0.4;
        }
        setArgs(args);
        vector<seq_type> seqs;
        size_t signatureSize = 0;
        readSecSigs(seqs, signatureSize, args.singleton_arg);

        if (args.topology_in_given)
        {
            if (cap == 0)
            {
                cap = seqs.size();
            }
            const string inputPath = args.topology_in_arg;
            string line;
            size_t i = 0;
            ifstream listStream(inputPath);
            vector<size_t> orders;
            while (getline(listStream, line))
            {
                if (orders.size() == cap)
                {
                    break;
                }
                sscanf(line.c_str(), "%zu", &i);
                orders.push_back(i);
            }
            compareSeqs_ordered(seqs, signatureSize, orders);
        }
        else
        {
            compareSeqs(seqs, signatureSize);
        }
    }
    else if (method == 2)
    {
        fprintf(stderr, "reorderedSigs ");
        reorderedSigs(args);
    }
    else if (method == 3)
    {
        size_t node = 0, seqID = 0;
        cout << "Reference Node: ";
        cin >> node;
        // cout << "Query Seq: ";
        // cin >> seqID;
        setArgs(args);
        sec_tree tree = readSecondaryTree();
        // clusters = clusterSignatures<sec_tree, seq_type>(seqs, signatureSize, seqCount);

        vector<size_t> seqs = tree.seqIDs[node];
        seqs.resize(min((size_t)5, seqs.size()));

        // for (size_t i : seqs)
        // {
        //     fprintf(stderr, "node %zu, seq %zu, similarity %.4f\n", node, i, tree.getNodeScore(node, i));
        // }

        for (size_t i : seqs)
        {
            fprintf(stderr, ">> node %zu, seq %zu, similarity %.4f\n", node, i, tree.getNodeScore(node, i));
            for (size_t j : seqs)
            {
                fprintf(stderr, "%zu,%zu,%.4f\n", i, j,
                        tree.calcSimilarityWrap(tree.getSeq(i), tree.getSeq(j)));
            }
        }

        tree.testNode(node);
    }
    else if (method == 4)
    {
        size_t node = 0, seqID = 0;
        cout << "Query Seq: ";
        cin >> seqID;

        args.method_arg = args.singleton_arg;

        calcMethod = args.method_arg;
        setArgs(args);
        sec_tree tree = readSecondaryTree();
        calcMethod = args.singleton_arg;
        double max_similarity = 0;
        size_t best_node = 0;
        tree.getTreeScore(seqID, best_node, max_similarity);
        fprintf(stderr, ">> best %zu, %.2f\n", best_node, max_similarity);
    }
    else if (method == 5)
    {
        fprintf(stderr, "sortWindow...\n");
        sortWindow(args);
    }
    else if (method == 6)
    {
        if (args.iteration_given)
        {
            runs = args.iteration_arg;
        }
        else
        {
            runs = 10;
        }
        fprintf(stderr, "getThreshold... runs %zu\n", runs);
        vector<seq_type> seqs;
        size_t signatureSize = 0;
        readSecSigs(seqs, signatureSize, args.singleton_arg);
        getThreshold(seqs, signatureSize);
    }

    else if (method == 7)
    {
        tree_meta.inputTreePath = args.topology_in_arg;
        tree_meta.outputTreePath = args.topology_out_arg;
        size_t acc_cnt = 0, acc_size = 0;

        fprintf(stderr, "Read tree from %s\n", tree_meta.inputTreePath);
        std::vector<std::string> words;
        boost::split(words, tree_meta.inputTreePath, boost::is_any_of("/"), boost::token_compress_on);
        fprintf(stderr, "%s\n", words[words.size() - 3].c_str());

        sec_tree tree = readSecondaryTree();
        string outFile = tree_meta.outputTreePath + words[words.size() - 3] + ".bin";
        // tree.printTreeMean(outFile, acc);
        // // dbgPrintSignatureIdx(stderr,tree.getMeanSig(1),tree.signatureSize);
        // fprintf(stdout, "Printed %zu node mean to %s\n", acc, outFile.c_str());

        if (args.force_split_arg)
        {
            fprintf(stdout, "Checking leaves only");
            tree.countLeavesSize(acc_cnt, acc_size);
        }
        else
        {
            tree.countTreeSize(acc_cnt, acc_size);
        }
        fprintf(stdout, "Printed %zu nodes with ~ %zu B node mean to %s\n", acc_cnt, acc_size, outFile.c_str());

        // fprintf(stderr, "Read sec tree from %s\n", args.topology_out_arg);

        // size_t signatureSize = 0;
        // vector<seq_type> seqs = readPartitionBF(args.topology_out_arg, signatureSize);
        // fprintf(stderr, "Loaded %zu windows... signatureSize %zu\n", seqs[1].size(), signatureSize);
        // dbgPrintSignatureIdx(stderr,seqs[1],signatureSize);
    }
    else if (method == 8)
    {
        // getAllSim
        if (!args.split_threshold_given)
        {
            args.split_threshold_given = true;
            args.split_threshold_arg = 0.4;
        }
        setArgs(args);
        vector<seq_type> seqs;
        size_t signatureSize = 0;
        readSecSigs(seqs, signatureSize, args.singleton_arg);

        vector<vector<size_t> > clusterGroup = compressClusterList(args.topology_in_arg);
        sepCluster_sec(clusterGroup, seqs, signatureSize);
    }

    return 0;
}
