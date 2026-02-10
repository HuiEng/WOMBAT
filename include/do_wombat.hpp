#include <random>

#include "wombat_tree.hpp"
#include "cluster.hpp"
// #include "stats.hpp"

using namespace std;

vector<cell_type> secToPrim(vector<vector<vector<cell_type>>> sec_seqs, size_t signatureSize)
{
    vector<cell_type> output;
    size_t maxWinNum = 0;
    for (vector<vector<cell_type>> seq : sec_seqs)
    {
        size_t winNum = seq.size();
        // fprintf(stderr, "winNum %zu \n", winNum);
        if (winNum > maxWinNum)
        {
            maxWinNum = winNum;
        }
        vector<cell_type> temp_sig(seq[0]);
        for (vector<cell_type> window : seq)
        {
            for (size_t i = 0; i < window.size(); i++)
            {
                temp_sig[i] |= window[i];
            }
        }
        output.insert(output.end(), temp_sig.begin(), temp_sig.end());
        // size_t bits = countSetBits(&temp_sig[0], signatureSize);
        // fprintf(stderr, "bits %zu \n", bits);
    }

    size_t seqCount = output.size() / signatureSize;
    signatureWidth = signatureSize * sizeof(cell_type);
    fprintf(stderr, "Transformed %zu seqs...maxWinNum %zu\n", seqCount, maxWinNum);
    fprintf(stderr, "bits %zu (max %zu)\n", countSetBits(&output[0], signatureSize), signatureSize * 8);
    // for (size_t i = signatureSize; i<output.size();i+=signatureSize){
    //     fprintf(stderr, "%zu,%.4f\n", i/signatureSize,  calcSimilarity(&output[0],&output[i],signatureSize));
    // }
    return output;
}

void testPrim(string inputFile)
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
    if (cap == 0)
    {
        cap = seqCount;
    }

    fprintf(stderr, "Loaded %zu seqs...signatureSize %zu\n", seqCount, signatureSize);
    for (size_t i = signatureSize; i < seqs.size(); i += signatureSize)
    {
        fprintf(stderr, "%zu,%.4f\n", i / signatureSize, calcSimilarity(&seqs[0], &seqs[i], signatureSize));
    }
}

template <typename tree_type, typename signature_type>
treeFrame clusterSignatures_Frame(const vector<signature_type> &seqs, size_t signatureSize, size_t seqCount, vector<size_t> &clusters)
{

    size_t firstNodes = 1;
    if (firstNodes > seqCount)
        firstNodes = seqCount;

    size_t offset = 0;

    tree_type tree(partree_capacity, signatureSize, seqs);
    tree.resizeMeans();

    if (tree_meta.readTree_)
    {
        offset = readTree(tree_meta.inputTreePath, tree);

        size_t leaves = loadSeqIDs(tree_meta.inputTreePath, tree);
        fprintf(stderr, "Loaded %zu leaves (& ambis); %zu potential_sigs\n", leaves, tree.potential_sigs.size());

        // tree.printTreeJson(stderr);
    }
    offset += firstNodes;
    vector<size_t> insertionList(partree_capacity - offset); // potential nodes idx except root; root is always 0
    vector<size_t> foo(cap);
    generateList(insertionList, foo, offset);

    createInitialTree(foo, insertionList, clusters, tree);

    for (size_t run = 0; run < iteration; run++)
    {
        if (debug_)
        {
            singleton++;
        }
        fprintf(stderr, "Iteration %zu (singleton = %zu)\n", run, singleton);

        tree.removeAmbi(insertionList);
        tree.updateTree();

        fprintf(stderr, "removeAmbi\n");
        tree.prepReinsert();

#pragma omp parallel for
        for (size_t idx : foo)
        {
            size_t clus = tree.reinsert(idx);
            printMsg("\n found %zu at %zu\n", idx, clus);
            clusters[idx] = clus;
        }
        tree.updateTree();

        if (tree_meta.writeTree_)
        {
            string temp = tree_meta.outputTreePath;
            temp = temp + "I" + to_string(run) + "/";
            filesystem::create_directories(temp.c_str());
            tree.printTree(temp.c_str(), insertionList.back());
            fprintf(stderr, "Printed tree to %s\n", temp.c_str());
        }
    }

    if (tree_meta.writeTree_ | tree_meta.writeJSON)
    {
        tree.printTreeJson(stdout);
    }

    tree.tidyFrame();
    if (tree_meta.writeTree_)
    {
        string temp = tree_meta.outputTreePath;
        temp = temp + "frame/";
        filesystem::create_directories(temp.c_str());
        tree.printTree(temp.c_str(), insertionList.back());
        fprintf(stderr, "Printed tree to %s\n", temp.c_str());
    }

    // Recursively destroy all locks
    tree.destroyLocks();
    return tree.copyTreeFrame(insertionList.back());
}

treeFrame do_wombat_secondary()
{
    treeFrame frame;
    string inputFile = args.input_arg;
    string outName = "WP-" + setArgs(args);

    vector<seq_type> seqs;
    size_t signatureSize = 0;
    if (args.multiple_arg)
    {
        seqs = readListPartitionBF(inputFile, signatureSize);
    }
    else
    {
        seqs = readPartitionBF(inputFile, signatureSize);
    }
    size_t seqCount = seqs.size();

    if (signatureSize == 0)
    {
        fprintf(stderr, "Something is wrong with the input data, please generate signature with diff params\n");
        return frame;
    }
    if (cap == 0)
    {
        cap = seqCount;
    }

    if (args.method_given)
    {
        calcMethod = args.method_arg;
        fprintf(stderr, "Calculating similarity using ");
        switch (calcMethod)
        {
        case 1:
            fprintf(stderr, "Jaccard Global\n");
            break;
        case 2:
            fprintf(stderr, "Jaccard Local\n");
            break;

        default:
            fprintf(stderr, "Matching windows\n");
            break;
        }
    }

    fprintf(stderr, "Loaded %zu seqs, signatureSize %zu...\n", seqs.size(), signatureSize);
    vector<cell_type> prim_seqs = secToPrim(seqs, signatureSize);
    vector<size_t> clusters(cap);
    frame = clusterSignatures_Frame<primary_tree, cell_type>(prim_seqs, signatureSize, seqCount, clusters);
    fprintf(stderr, "writing output... to %s\n", outName.c_str());
    FILE *pFile = fopen(outName.c_str(), "w");
    outputClusters(pFile, clusters);

    return frame;
}

template <typename tree_type, typename signature_type>
treeFrame clusterSignatures_Frame_sec(const vector<signature_type> &seqs, size_t signatureSize, size_t seqCount, vector<size_t> &clusters, const vector<seq_type> &seqs_sec, size_t signatureSize_sec)
{

    size_t firstNodes = 1;
    if (firstNodes > seqCount)
        firstNodes = seqCount;

    size_t offset = 0;

    wombat_tree<tree_type, signature_type> tree(partree_capacity,
                                                signatureSize, seqs,
                                                signatureSize_sec, seqs_sec);

    if (tree_meta.readTree_)
    {
        offset = readTree(tree_meta.inputTreePath, tree.helper_tree);

        size_t leaves = loadSeqIDs(tree_meta.inputTreePath, tree.helper_tree);
        fprintf(stderr, "Loaded %zu leaves (& ambis); %zu potential_sigs\n", leaves, tree.helper_tree.potential_sigs.size());

        // tree.printTreeJson(stderr);
    }
    offset += firstNodes;
    vector<size_t> insertionList(partree_capacity - offset); // potential nodes idx except root; root is always 0
    vector<size_t> foo(cap);
    generateList(insertionList, foo, offset);

    if (!tree_meta.readTree_)
    {
        createInitialTree(foo, insertionList, clusters, tree.helper_tree);
//         tree.helper_tree.prepReinsert();

// #pragma omp parallel for
//         for (size_t idx : foo)
//         {
//             size_t clus = tree.helper_tree.reinsert(idx);
//             clusters[idx] = clus;
//         }
//         tree.helper_tree.updateTree();
//         if (tree_meta.writeTree_)
//         {
//             string temp = tree_meta.outputTreePath;
//             temp = temp + "pre/";
//             filesystem::create_directories(temp.c_str());
//             tree.helper_tree.printTree(temp.c_str(), insertionList.back());
//             fprintf(stderr, "Printed tree to pre tree\n");
//         }
    }
    tree.reserve_sec(insertionList.back());
    // print_ = true;

    for (size_t run = 0; run < iteration; run++)
    {
        if (debug_)
        {
            singleton++;
        }
        fprintf(stderr, "Iteration %zu (singleton = %zu)\n", run, singleton);

        tree.helper_tree.removeAmbi(insertionList);
        tree.updateTree();
        // tree.helper_tree.mergeTree(insertionList);
        // tree.lastNode = insertionList.back();

        fprintf(stderr, "removeAmbi\n");
        tree.prepReinsert();

#pragma omp parallel for
        for (size_t idx : foo)
        {
            size_t clus = tree.reinsert_sec(idx);
            printMsg("\n found %zu at %zu\n", idx, clus);
            clusters[idx] = clus;
        }
        tree.helper_tree.updateTree();

        if (tree_meta.writeTree_)
        {
            string temp = tree_meta.outputTreePath;
            temp = temp + "I" + to_string(run) + "/";
            filesystem::create_directories(temp.c_str());
            tree.helper_tree.printTree(temp.c_str(), insertionList.back());
            fprintf(stderr, "Printed tree to %s\n", temp.c_str());
        }
        // size_t seqID = 1845;
        // tree.helper_tree.getAllBottom();
        // for (size_t node : tree.helper_tree.all_leaves)
        // {
        //     fprintf(stderr, "node %zu, %.4f\n", tree.helper_tree.remap_vec[node],
        //             tree.helper_tree.calcSimilarityWrap(tree.helper_tree.getMeanSig(node), tree.helper_tree.getSeq(seqID)));
        // }
    }

    if (tree_meta.writeTree_ | tree_meta.writeJSON)
    {
        tree.helper_tree.printTreeJson(stdout, true);
#pragma omp parallel for
        for (size_t &clus : clusters)
        {
            clus = tree.helper_tree.remap_vec[clus];
        }
    }

    // tree.helper_tree.tidyFrame();
    // if (tree_meta.writeTree_)
    // {
    //     string temp = tree_meta.outputTreePath;
    //     temp = temp + "frame/";
    //     filesystem::create_directories(temp.c_str());
    //     tree.helper_tree.printTree(temp.c_str(), insertionList.back());
    //     fprintf(stderr, "Printed tree to %s\n", temp.c_str());
    // }

    // Recursively destroy all locks
    tree.helper_tree.destroyLocks();
    return tree.helper_tree.copyTreeFrame(insertionList.back());
}

treeFrame do_wombat_primary()
{
    treeFrame frame;
    string inputFile = args.input2_arg;
    // string outName = "WP-" + setArgs(args);
    string outName = setArgs(args);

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
    if (cap == 0)
    {
        cap = seqCount;
    }

    fprintf(stderr, "Loaded %zu seqs...signatureSize %zu\n", seqCount, signatureSize);

    if (signatureSize == 0)
    {
        fprintf(stderr, "Something is wrong with the input data, please generate signature with diff params\n");
        return frame;
    }

    vector<seq_type> seqs_sec;
    size_t signatureSize_sec = 0;
    string inputFile_sec = args.input_arg;
    if (args.multiple_arg)
    {
        seqs_sec = readListPartitionBF(inputFile_sec, signatureSize_sec);
    }
    else
    {
        seqs_sec = readPartitionBF(inputFile_sec, signatureSize_sec);
    }
    fprintf(stderr, "Loaded %zu secondary seqs...signatureSize %zu\n", seqs_sec.size(), signatureSize_sec);
    if (args.method_given)
    {
        calcMethod = args.method_arg;
        sec_method_print(calcMethod);
    }

    vector<size_t> clusters(cap);
    frame = clusterSignatures_Frame_sec<primary_tree, cell_type>(seqs, signatureSize, seqCount, clusters, seqs_sec, signatureSize_sec);
    // frame = clusterSignatures_Frame_sec<sec_tree, seq_type>(seqs_sec, signatureSize_sec, seqCount, clusters, seqs_sec, signatureSize_sec);

    fprintf(stderr, "writing output... to %s\n", outName.c_str());
    FILE *pFile = fopen(outName.c_str(), "w");
    outputClusters(pFile, clusters);

    return frame;
}