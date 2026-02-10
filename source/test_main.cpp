#include <random>
#include <regex>
#include <boost/algorithm/string/classification.hpp>
#include <boost/algorithm/string/split.hpp>
#include "tree_main_cmdline.hpp"
#include "primary_tree.hpp"
#include "cluster.hpp"
#include "similarity2.hpp"
// #include "stats.hpp"

using namespace std;
static tree_main_cmdline args; // Command line switches and arguments
#define _BITSIZE 7200

template <typename tree_type>
size_t loadSeqIDs_only(const string folder, tree_type &tree)
{
    string s;
    size_t leaves = 0;
    size_t leaf = 0;
    string delimiter = ",";

    // Read from the text file
    ifstream listStream((folder + "clusters.txt").c_str());

    // read potential_sigs
    getline(listStream, s);
    size_t pos = 0;
    while ((pos = s.find(delimiter)) != string::npos)
    {
        string seqIDStr = s.substr(0, pos);
        size_t seqID = 0;
        sscanf(seqIDStr.c_str(), "%zu", &seqID);
        s.erase(0, pos + 1);
        tree.potential_sigs.push_back(seqID);
    }
    fprintf(stderr, "Loaded %zu potential_sigs from %s\n", tree.potential_sigs.size(), (folder + "clusters.txt").c_str());

    while (getline(listStream, s))
    {
        size_t pos = s.find(">");
        string node = s.substr(0, pos);
        sscanf(node.c_str(), "%zu", &leaf);
        s.erase(0, pos + 1);
        string seqIDStr = "";
        size_t seqID = 0;
        set<size_t> parents;
        while ((pos = s.find(delimiter)) != string::npos)
        {
            seqIDStr = s.substr(0, pos);
            sscanf(seqIDStr.c_str(), "%zu", &seqID);
            s.erase(0, pos + 1);

            tree.seqIDs[leaf].push_back(seqID);
        }
        leaves++;
    }

    // Close the file
    listStream.close();

    return leaves;
}

// output signature size, if file too big => return empty "sigs", use readSignaturesBatch
template <typename tree_type>
size_t testTree(const string folder)
{
    // read signatureSize
    string line;
    ifstream listStream((folder + "tree.txt").c_str());
    getline(listStream, line);
    size_t signatureSize = 0;
    sscanf(line.c_str(), "%zu", &signatureSize);
    signatureWidth = signatureSize * sizeof(cell_type);
    getline(listStream, line);
    sscanf(line.c_str(), "%zu", &partree_capacity);
    listStream.close();

    // readTree
    tree_type tree(partree_capacity, signatureSize);
    tree.resizeMeans();
    size_t offset = readTree(folder, tree);

    loadSeqIDs_only(folder, tree);
    tree.printTreeJson(stdout);

    return offset;
}

void rewriteTree(FILE *stream, string s, vector<size_t> &remap_vec, size_t &remap)
{
    char node_type = 0;
    size_t parent = 0;
    size_t child = 0;
    string delimiter = ">";

    size_t pos = s.find(delimiter);

    sscanf(s.substr(0, pos).c_str(), "%zu%s", &parent, &node_type);
    fprintf(stream, "%zu%s>", remap_vec[parent], &node_type);
    s.erase(0, pos + 1);

    delimiter = ",";
    string childStr = "";
    while ((pos = s.find(delimiter)) != string::npos)
    {
        childStr = s.substr(0, pos);
        if (childStr[0] == '-')
        {
            childStr = s.substr(1, pos - 1);
            fprintf(stream, "-");
        }
        sscanf(childStr.c_str(), "%zu", &child);
        s.erase(0, pos + 1);
        remap_vec[child] = ++remap;
        fprintf(stream, "%zu,", remap_vec[child]);
    }
    fprintf(stream, "\n");
}

void rewriteClusters(const string folder, const string outFolder, vector<size_t> &remap_vec)
{
    string s;
    size_t leaves = 0;
    size_t leaf = 0;
    string delimiter = ",";

    // Read from the text file
    ifstream listStream((folder + "clusters.txt").c_str());
    FILE *cFile = fopen((outFolder + "clusters.txt").c_str(), "w");

    // read potential_sigs
    getline(listStream, s);
    fprintf(cFile, "%s\n", s.c_str());

    while (getline(listStream, s))
    {
        size_t pos = s.find(">");
        string node = s.substr(0, pos);
        sscanf(node.c_str(), "%zu", &leaf);
        s.erase(0, pos + 1);
        fprintf(cFile, "%zu>%s\n", remap_vec[leaf], s.c_str());
        leaves++;
    }

    // Close the file
    listStream.close();

    fprintf(stderr, "Loaded %zu leaves\n", leaves);
}

template <typename tree_type>
size_t remapTree(const string folder, const string outFolder)
{
    string line;

    // Read from the text file
    ifstream listStream((folder + "tree.txt").c_str());
    FILE *tFile = fopen((outFolder + "tree.txt").c_str(), "w");

    // read signatureSize
    getline(listStream, line);
    fprintf(tFile, "%s\n", line.c_str());

    // read last nodeIdx
    getline(listStream, line);
    fprintf(tFile, "%s\n", line.c_str());

    size_t offset = 0;
    sscanf(line.c_str(), "%zu", &offset);
    vector<size_t> remap_vec(offset);
    size_t remap = 0;

    while (getline(listStream, line))
    {
        rewriteTree(tFile, line, remap_vec, remap);
    }

    // Close the file
    listStream.close();

    rewriteClusters(folder, outFolder, remap_vec);

    return offset;
}

// -i inputsigs, -q order.list, -w outputsigs
template <typename cmdline_type>
static void reorderedSigs(cmdline_type args)
{
    string inputFile = args.input_arg;

    vector<cell_type> seqs;
    size_t signatureSize = readSignatures(inputFile, seqs);
    signatureWidth = signatureSize * sizeof(cell_type);
    size_t seqCount = seqs.size() / signatureSize;
    fprintf(stderr, "Loaded %zu seqs...signatureSize %zu\n", seqCount, signatureSize);

    const string outputPath = args.topology_out_arg;
    ofstream wf(outputPath, ios::out | ios::binary);
    writeInt(wf, signatureSize);
    size_t n = 0;

    if (args.force_split_arg)
    {
        vector<size_t> foo(seqCount);
#pragma omp parallel for num_threads(4)
        for (size_t i = 0; i < seqCount; i++)
        {
            foo[i] = i;
        }

        shuffle(foo.begin(), foo.end(), default_random_engine(seed));
        FILE *pFile = fopen(args.topology_in_arg, "w");
        for (size_t i : foo)
        {
            fprintf(pFile, "%zu\n", i);
            wf.write((char *)&seqs[i * signatureSize], signatureSize);
        }
        n = seqCount;
    }
    else
    {
        const string inputPath = args.topology_in_arg;
        string line;
        size_t i = 0;
        ifstream listStream(inputPath);
        while (getline(listStream, line))
        {
            sscanf(line.c_str(), "%zu", &i);
            wf.write((char *)&seqs[i * signatureSize], signatureSize);
            n++;
        }
    }

    wf.close();
    fprintf(stderr, "output %zu seqs\n", n);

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

// read a tree and insert one seq at a time to check similarity status
primary_tree readPrimaryTree(bool loadNodes = true)
{
    vector<cell_type> seqs;
    size_t signatureSize = 0;

    if (args.multiple_arg)
    {
        // clusters = clusterSignaturesList(inputFile);
        signatureSize = readList(args.input_arg, seqs);
        fprintf(stderr, "Read List\n");
    }
    else
    {
        signatureSize = readSignatures(args.input_arg, seqs);
    }
    signatureWidth = signatureSize * sizeof(cell_type);
    size_t seqCount = seqs.size() / signatureSize;
    fprintf(stderr, "Loaded %zu seqs... signatureSize %zu\n", seqCount, signatureSize);
    if (cap == 0)
    {
        cap = seqCount;
    }

    primary_tree tree(partree_capacity, signatureSize, seqs);
    tree.resizeMeans();
    readTree(tree_meta.inputTreePath, tree);
    if (loadNodes)
    {
        size_t leaves = loadSeqIDs(tree_meta.inputTreePath, tree);
        fprintf(stderr, "Loaded %zu leaves (& ambis)\n", leaves);
    }
    return tree;
}

void testTreeStatus()
{
    primary_tree tree = readPrimaryTree();
    vector<size_t> foo(cap);

    if (singleton != 1)
    {
        cap = 1;
        foo.resize(cap);
        foo[0] = singleton;
    }
    else
    {
#pragma omp parallel for
        for (int i = 0; i < cap; i++)
        {
            foo[i] = i;
        }

        if (random_)
        {
            // unsigned seed = chrono::system_clock::now().time_since_epoch().count();
            shuffle(foo.begin(), foo.end(), default_random_engine(seed));
        }
    }

    vector<size_t> flags(cap);
#pragma omp parallel for
    for (size_t i = 0; i < cap; i++)
    {
        printMsg("inserting %zu\n", foo[i]);
        flags[foo[i]] = tree.getStatus(foo[i]);
    }

    printStatusFlag(flags);

    // vector<size_t> children = tree.childLinks[0];
    // size_t first_child = children[0];

    // for (size_t child:children){
    //     fprintf(stderr,"%zu,%.4f\n", child, tree.calcSimilarityWrap(tree.getMeanSig(first_child),tree.getMeanSig(child)));
    // }
}

// read clusters.txt and output to output.txt
void cluster2output(const string folder)
{
    smatch m;
    regex e("\\b((prim-)|(sec-))([^/]*)");
    regex_search(folder, m, e);
    string outName = folder + m[0].str() + "_output.txt";

    FILE *pFile = fopen(outName.c_str(), "w");
    string s;
    size_t leaves = 0;
    string delimiter = ",";

    // Read from the text file
    ifstream listStream((folder + "clusters.txt").c_str());

    // ignore potential_sigs
    getline(listStream, s);

    while (getline(listStream, s))
    {
        size_t pos = s.find(">");
        const char *node = s.substr(0, pos).c_str();
        s.erase(0, pos + 1);

        while ((pos = s.find(delimiter)) != string::npos)
        {
            fprintf(pFile, "%s,%s\n", s.substr(0, pos).c_str(), node);
            s.erase(0, pos + 1);
        }
        leaves++;
    }

    // Close the file
    listStream.close();
    fprintf(stderr, "loaded %zu clusters (including empty ones) to \n%s\n", leaves, outName.c_str());
}

size_t compareSeqs(vector<cell_type> &seqs, size_t signatureSize)
{
    size_t seqCount = seqs.size() / signatureSize;

    if (signatureSize == 0)
    {
        fprintf(stderr, "Something is wrong with the input data, please generate signature with diff params\n");
        return 0;
    }
    fprintf(stderr, "Loaded %zu seqs, signatureSize %zu...\n", seqCount, signatureSize);

    for (size_t i = 1; i < seqCount; i++)
    {
        fprintf(stderr, "%zu,", i);
        fprintf(stderr, "%.4f\n", calcSimilarity(&seqs[0], &seqs[i * signatureSize], signatureSize));
    }

    return 1;
}

size_t compareSeqs_ordered(vector<cell_type> &seqs, size_t signatureSize, vector<size_t> orders)
{
    size_t seqCount = seqs.size() / signatureSize;

    if (signatureSize == 0)
    {
        fprintf(stderr, "Something is wrong with the input data, please generate signature with diff params\n");
        return 0;
    }
    fprintf(stderr, "Loaded %zu seqs, signatureSize %zu...reference size %zu\n", seqCount, signatureSize, orders.size());

    for (size_t i : orders)
    {
        fprintf(stderr, "%zu,", i);
        fprintf(stderr, "%.4f\n", calcSimilarity(&seqs[orders[0] * signatureSize], &seqs[i * signatureSize], signatureSize));
    }

    return 1;
}

vector<size_t> further_filter(vector<cell_type> &seqs, size_t signatureSize, vector<size_t> orders, vector<size_t> &seqIDs)
{
    size_t oldSize = orders.size();
    while (oldSize != seqIDs.size())
    {
        orders = seqIDs;
        for (size_t m = 0; m < orders.size() - 1; m++)
        {
            size_t i = orders[m];
            for (size_t n = m + 1; n < orders.size(); n++)
            {
                size_t j = orders[n];
                double sim = calcSimilarity(&seqs[i * signatureSize], &seqs[j * signatureSize], signatureSize);
                if (sim < stay_threshold)
                {
                    seqIDs.erase(std::remove(seqIDs.begin(), seqIDs.end(), j), seqIDs.end());
                }
            }
        }
        oldSize = seqIDs.size();
    }

    return seqIDs;
}

vector<size_t> compareSeqs_ordered_staph(vector<cell_type> &seqs, size_t signatureSize, vector<size_t> orders, size_t threshold = 50)
{
    vector<size_t> seqIDs(orders);
    size_t oldSize = seqIDs.size();
    // size_t seqCount = seqs.size() / signatureSize;

    if (signatureSize == 0)
    {
        fprintf(stderr, "Something is wrong with the input data, please generate signature with diff params\n");
        return seqIDs;
    }
    // fprintf(stderr, "Checking %zu seqs ordered, signatureSize %zu\n", oldSize, signatureSize);

    if (orders.size() < threshold)
    {
        seqIDs.clear();
        return seqIDs;
    }

    vector<vector<size_t>> acc_cnt(orders.size());

    for (size_t m = 0; m < orders.size() - 1; m++)
    {
        size_t i = orders[m];
        acc_cnt[m].push_back(i);
        for (size_t n = m + 1; n < orders.size(); n++)
        {
            size_t j = orders[n];
            double sim = calcSimilarity(&seqs[i * signatureSize], &seqs[j * signatureSize], signatureSize);
            if (sim > stay_threshold)
            {
                // seqIDs.erase(std::remove(seqIDs.begin(), seqIDs.end(), j), seqIDs.end());
                acc_cnt[m].push_back(j);
                acc_cnt[n].push_back(i);
            }
        }
    }

    // for (vector<size_t> &candidates : acc_cnt)
    // {
    //     fprintf(stdout, ">>Checking %zu with %zu elements..\n", candidates[0], candidates.size());
    //     // for (size_t n : candidates)
    //     // {
    //     //     fprintf(stdout, "%zu\n", n);
    //     // }
    // }

#pragma omp parallel for
    for (vector<size_t> &candidates : acc_cnt)
    {
        size_t cnt = candidates.size();
        if (cnt > threshold)
        {
            further_filter(seqs, signatureSize, orders, candidates);
        }
    }

    size_t max = 0, i = 0;
    int best = -1;
    for (vector<size_t> candidates : acc_cnt)
    {
        size_t cnt = candidates.size();
        if (cnt > max)
        {
            max = cnt;
            best = i;
        }
        i++;
    }
    if (max > 0)
    {
        seqIDs = acc_cnt[best];
        // fprintf(stdout, "best %zu with %zu matches...\n", orders[best], max);
    }
    else
    {
        seqIDs.clear();
    }

    // while (oldSize != seqIDs.size())
    // {
    //     orders = seqIDs;
    //     for (size_t m = 0; m < orders.size() - 1; m++)
    //     {
    //         size_t i = orders[m];
    //         for (size_t n = m + 1; n < orders.size(); n++)
    //         {
    //             size_t j = orders[n];
    //             double sim = calcSimilarity(&seqs[i * signatureSize], &seqs[j * signatureSize], signatureSize);
    //             if (sim <  stay_threshold)
    //             {
    //                 seqIDs.erase(std::remove(seqIDs.begin(), seqIDs.end(), j), seqIDs.end());
    //             }
    //         }
    //     }
    //     oldSize = seqIDs.size();
    // }

    return seqIDs;
}

vector<size_t> compareSeqs_subset(vector<cell_type> &seqs, size_t signatureSize, const size_t seqCount)
{
    vector<size_t> seqIDs(seqCount);
#pragma omp parallel for
    for (int i = 0; i < seqCount; i++)
    {
        seqIDs[i] = i;
    }
    if (signatureSize == 0)
    {
        fprintf(stderr, "Something is wrong with the input data, please generate signature with diff params\n");
        return seqIDs;
    }

    vector<bitset<_BITSIZE>> acc_cnt(seqCount);
    for (size_t m = 0; m < seqCount - 1; m++)
    {
        acc_cnt[m].set(m);
        for (size_t n = m + 1; n < seqCount; n++)
        {
            double sim = calcSimilarity(&seqs[m * signatureSize], &seqs[n * signatureSize], signatureSize);
            if (sim > stay_threshold)
            {
                // seqIDs.erase(std::remove(seqIDs.begin(), seqIDs.end(), j), seqIDs.end());
                acc_cnt[m].set(n);
                acc_cnt[n].set(m);
            }
        }
    }

    vector<bitset<_BITSIZE>> results(seqCount);
#pragma omp parallel for
    for (size_t n = 0; n < seqCount; n++)
    {
        bitset<_BITSIZE> candidates = acc_cnt[n];
        size_t cnt = candidates.count();
        bitset<_BITSIZE> temp(candidates);
        if (cnt > 1)
        {
            for (size_t i = 0; i < seqCount; i++)
            {
                if (candidates.test(i))
                {
                    temp &= acc_cnt[i];
                }
            }
            results[n] = temp;
        }
        // fprintf(stderr,"%zu,%zu,%zu\n", n, cnt, candidates.count());
    }

    size_t max = 0, i = 0;
    int best = 0;
    for (bitset<_BITSIZE> candidates : results)
    {
        size_t cnt = candidates.count();
        if (cnt > max)
        {
            max = cnt;
            best = i;
        }
        // fprintf(stderr,">%zu,%zu,%zu\n", i, best, cnt);
        i++;
    }

    seqIDs.clear();
    if (best >= 0)
    {
        for (size_t i = 0; i < seqCount; i++)
        {
            if (acc_cnt[best].test(i))
            {
                seqIDs.push_back(i);
            }
        }
    }
    // fprintf(stderr,">>>%zu,%zu\n", best, seqIDs.size());

    return seqIDs;
}

// // match id to seqlist
// void test()
// {
//     args.split_threshold_given = true;
//         setArgs(args);

//         // string outFolder = regex_replace(args.topology_in_arg, std::regex("insert_mlst"), "filtered_insert_mlst");

//         string outFolder = args.topology_out_arg;
//         filesystem::create_directories(outFolder.c_str());
//         fprintf(stdout, "Stored output in %s \n", outFolder.c_str());

//         vector<string> files;

//         if (args.force_split_arg)
//         {
//             fprintf(stdout, "Reading list %s\n", args.input_arg);
//             ifstream listStream(args.input_arg);
//             string line;
//             while (getline(listStream, line))
//             {
//                 files.push_back(line.c_str());
//             }

//         }
//         else
//         {
//             files.push_back(args.input_arg);
//         }

//         const string refFile="/home/hui/benchmark-13/staph/staph-prim.list";
//         string line;
//         ifstream listStream(refFile);
//         vector<string> seqs;
//         while (getline(listStream, line))
//         {
//             seqs.push_back(line);
//         }

//         // #pragma omp parallel for num_threads(4)
//         for (string inputFile : files)
//         {
//             const string raw = fs::path(inputFile).filename();
//             string outFile = outFolder + "filtered-" + raw;
//             FILE *pFile = fopen(outFile.c_str(), "w");
//             size_t i = 0,cnt=0;
//             ifstream listStream(inputFile);
//             cout <<inputFile<<endl;
//             vector<size_t> orders;
//             while (getline(listStream, line))
//             {
//                 sscanf(line.c_str(), "%zu", &i);
//                 fprintf(pFile, "%s\n", seqs[i].c_str());
//                 cnt++;

//             }

//             fclose(pFile);
//             fprintf(stdout, ">Printed %zu seqs to %s\n", cnt, outFile.c_str());
// }



int test_main(int argc, char *argv[])
{
    fprintf(stderr, "Select test method with -m (and corresponding params):\n");
    fprintf(stderr, "(0) testTree, print Tree structure\n");
    fprintf(stderr, "(1) cluster2output\n");
    fprintf(stderr, "(2) testTreeStatus\n");
    fprintf(stderr, "(3) reorderedSigs\n");
    fprintf(stderr, "(4) printTreeJson_noRootLeaf\n");
    fprintf(stderr, "(5) remapTree\n");
    fprintf(stderr, "(6) compareSeqs\n");
    fprintf(stderr, "(7) printTreeMean\n");
    fprintf(stderr, "(8) compareSeqs subset\n");
    fprintf(stderr, "(9) testNode [-i inputFile] [-q input tree] [-f for all node]\n");
    fprintf(stderr, "(10) getAllSim [-i inputFile] [-q ground truth cluster]\n");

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
        testTree<primary_tree>(args.topology_in_arg);
    }
    else if (method == 1)
    {
        cluster2output(args.topology_in_arg);
    }
    else if (method == 2)
    {
        setArgs(args);
        testTreeStatus();
    }
    else if (method == 3)
    {
        reorderedSigs(args);
    }
    else if (method == 4)
    {
        setArgs(args);
        primary_tree tree = readPrimaryTree();
        cap = args.sizeCap_arg;
        tree.printTreeJson_noRootLeaf(stdout);
        tree.updateAll();
        tree.printTreeJson_noRootLeaf(stdout);
    }
    else if (method == 5)
    {
        if (!args.topology_out_given)
        {
            fprintf(stderr, "please use -w for the output folder\n");
            exit(1);
        }
        filesystem::create_directories(args.topology_out_arg);
        remapTree<primary_tree>(args.topology_in_arg, args.topology_out_arg);
    }
    else if (method == 6)
    {
        args.split_threshold_given = true;
        setArgs(args);
        string inputFile = args.input_arg;

        vector<cell_type> seqs;
        size_t signatureSize = 0;
        if (args.multiple_arg)
        {
            // clusters = clusterSignaturesList(inputFile);
            signatureSize = readList(inputFile, seqs);
        }
        else
        {
            signatureSize = readSignatures(inputFile, seqs);
        }
        signatureWidth = signatureSize * sizeof(cell_type);

        size_t seqCount = seqs.size() / signatureSize;
        fprintf(stderr, "Loaded %zu seqs ordered, signatureSize %zu...\n", seqCount, signatureSize);

        if (args.force_split_arg)
        {
            const string inputPath = args.topology_in_arg;
            string outFolder = regex_replace(args.topology_in_arg, std::regex("insert_mlst"), "filtered_insert_mlst");
            filesystem::create_directories(outFolder.c_str());
            fprintf(stdout, "Stored output in %s \n", outFolder.c_str());
            vector<string> files;

            for (const auto &entry : fs::directory_iterator(inputPath))
            {
                files.push_back(fs::path(entry.path()).filename());
            }

#pragma omp parallel for num_threads(4)
            for (string raw : files)
            {
                string outFile = outFolder + raw;

                string line;
                size_t i = 0;
                ifstream listStream((args.topology_in_arg + raw).c_str());
                vector<size_t> orders;
                while (getline(listStream, line))
                {
                    sscanf(line.c_str(), "%zu", &i);
                    orders.push_back(i);
                }

                vector<size_t> seqIDs = compareSeqs_ordered_staph(seqs, signatureSize, orders);
                size_t cnt = seqIDs.size();
                if (cnt > 1)
                {
                    FILE *pFile = fopen(outFile.c_str(), "w");
                    for (size_t i : seqIDs)
                    {
                        fprintf(pFile, "%zu\n", i);
                    }
                    fclose(pFile);
                    fprintf(stdout, ">Printed %zu seqs to %s\n", cnt, raw.c_str());
                }
                else
                {
                    fprintf(stdout, "Done %s\n", raw.c_str());
                }
            }
        }
        else if (args.topology_in_given)
        {
            if (cap == 0)
            {
                cap = seqCount;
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

    else if (method == 7)
    {
        tree_meta.inputTreePath = args.topology_in_arg;
        tree_meta.outputTreePath = args.topology_out_arg;
        size_t acc_cnt = 0, acc_size = 0;

        fprintf(stderr, "Read tree from %s\n", tree_meta.inputTreePath);
        std::vector<std::string> words;
        boost::split(words, tree_meta.inputTreePath, boost::is_any_of("/"), boost::token_compress_on);
        fprintf(stderr, "%s\n", words[words.size() - 3].c_str());

        // primary_tree tree = readPrimaryTree(false);
        // string outFile = tree_meta.outputTreePath + words[words.size() - 3] + ".bin";
        // // tree.printTreeMean(outFile, acc);
        // tree.countTreeSize(acc_cnt, acc_size);
        // fprintf(stdout, "Printed %zu nodes with ~ %zu B node mean to %s\n", acc_cnt, acc_size, outFile.c_str());

        primary_tree tree = readPrimaryTree();
        tree.dbgprintMeanSig(args.singleton_arg);

        // string inputFile = args.topology_out_arg;
        // inputFile = inputFile + "1.bin";
        // fprintf(stderr, "Read tree from %s\n", inputFile.c_str());

        // vector<cell_type> seqs;
        // size_t signatureSize = readSignatures(inputFile.c_str(), seqs);
        // signatureWidth = signatureSize * sizeof(cell_type);
        // size_t seqCount = seqs.size() / signatureSize;
        // fprintf(stderr, "Loaded %zu seqs... signatureSize %zu\n", seqCount, signatureSize);
    }
    else if (method == 8)
    {
        args.split_threshold_given = true;
        setArgs(args);

        // string outFolder = regex_replace(args.topology_in_arg, std::regex("insert_mlst"), "filtered_insert_mlst");

        string outFolder = args.topology_out_arg;
        filesystem::create_directories(outFolder.c_str());
        fprintf(stderr, "Stored output in %s \n", outFolder.c_str());

        vector<string> files;

        if (args.force_split_arg)
        {
            fprintf(stderr, "Reading list %s\n", args.input_arg);
            ifstream listStream(args.input_arg);
            string line;
            while (getline(listStream, line))
            {
                files.push_back(line.c_str());
            }
        }
        else
        {
            files.push_back(args.input_arg);
        }

#pragma omp parallel for num_threads(4)
        for (string inputFile : files)
        {
            vector<cell_type> seqs;
            size_t signatureSize = 0;
            if (args.multiple_arg)
            {
                signatureSize = readList(inputFile, seqs);
            }
            else
            {
                signatureSize = readSignatures(inputFile, seqs);
            }
            signatureWidth = signatureSize * sizeof(cell_type);

            size_t seqCount = seqs.size() / signatureSize;
            // fprintf(stderr, "Loaded %zu seqs ordered, signatureSize %zu...\n", seqCount, signatureSize);

            const string raw = fs::path(inputFile).filename();

            string outFile = outFolder + "filtered-" + raw;

            // vector<size_t> orders(seqCount);

            // for (int i = 0; i < seqCount; i++)
            // {
            //     orders[i] = i;
            // }

            // vector<size_t> seqIDs = compareSeqs_(seqs, signatureSize, orders, 1);
            vector<size_t> seqIDs = compareSeqs_subset(seqs, signatureSize, seqCount);
            size_t cnt = seqIDs.size();
            if (cnt > 1)
            {

                FILE *pFile = fopen(outFile.c_str(), "w");
                ifstream listStream(inputFile.c_str());
                string line;
                size_t i = 0, n = 0;
                while (getline(listStream, line))
                {

                    if (i == seqIDs[n])
                    {
                        fprintf(pFile, "%s\n", line.c_str());
                        n++;
                    }
                    i++;
                }

                fclose(pFile);
                fprintf(stdout, ">Printed %zu seqs to %s\n", cnt, outFile.c_str());
            }
            else
            {
                fprintf(stdout, "Done %s\n", raw.c_str());
            }
        }
        fprintf(stdout, "Finished compareSeqs subset\n");
    }
    else if (method == 9)
    {

        setArgs(args);
        primary_tree tree = readPrimaryTree();
        size_t node = 0, seqID = 0;
        cout << "Query Seq: ";
        cin >> seqID;

        if (args.force_split_arg)
        {
            tree.getAllBottom();
            for (size_t node : tree.all_leaves)
            {
                fprintf(stderr, "node %zu,seqID %zu, %.4f\n", node, seqID,
                        tree.calcSimilarityWrap(tree.getMeanSig(node), tree.getSeq(seqID)));
            }
        }
        else
        {
            cout << "Reference Node: ";
            cin >> node;
            fprintf(stderr, "node %zu,seqID %zu, %.4f\n", node, seqID,
                    tree.calcSimilarityWrap(tree.getMeanSig(node), tree.getSeq(seqID)));
        }
    }
    else if (method == 10)
    {
        // getAllSim

        vector<cell_type> seqs;
        size_t signatureSize = 0;

        if (args.multiple_arg)
        {
            // clusters = clusterSignaturesList(inputFile);
            signatureSize = readList(args.input_arg, seqs);
            fprintf(stderr, "Read List\n");
        }
        else
        {
            signatureSize = readSignatures(args.input_arg, seqs);
        }
        signatureWidth = signatureSize * sizeof(cell_type);
        size_t seqCount = seqs.size() / signatureSize;
        fprintf(stderr, "Loaded %zu seqs... signatureSize %zu\n", seqCount, signatureSize);
        if (cap == 0)
        {
            cap = seqCount;
        }

        vector<vector<size_t>> clusterGroup = compressClusterList(args.topology_in_arg);
        sepCluster(clusterGroup, seqs, signatureSize);
    }

    return 0;
}
