#include <random>
#include "wombat_tree.hpp"
#include "cluster.hpp"
// #include "stats.hpp"

// typedef wombat_tree_secondary tree_type;

using namespace std;

template <typename tree_type, typename signature_type>
vector<size_t> clusterSignaturesWombat_Frame(const vector<signature_type> &seqs, size_t signatureSize, size_t seqCount, treeFrame &frame)
{
    vector<size_t> clusters(cap);

    size_t firstNodes = 1;
    if (firstNodes > seqCount)
        firstNodes = seqCount;

    size_t offset = frame.offset;

    tree_type tree(partree_capacity, signatureSize, seqs, frame);
    tree.resizeMeans();

    tree.convertFromFrame(frame);
    tree.updateTree();
    tree.printTreeJson(stdout);
    string writePath = tree_meta.outputTreePath;
    writePath += "results/";

    offset += firstNodes;
    vector<size_t> insertionList(partree_capacity - offset); // potential nodes idx except root; root is always 0
    vector<size_t> foo(cap);
    generateList(insertionList, foo, offset);

    tree.expandInitialTree(insertionList);
    if (tree_meta.writeTree_)
    {
        string temp = tree_meta.outputTreePath;
        temp = temp + "exp/";
        filesystem::create_directories(temp.c_str());
        tree.printTree(temp.c_str(), insertionList.back());
        fprintf(stderr, "Printed  to expanded tree\n");
    }

    //     createInitialTree(foo, insertionList, clusters, tree);
    //     if (tree_meta.writeTree_)
    //     {
    //         tree.printTree(tree_meta.outputTreePath, insertionList.back());
    //         fprintf(stderr, "\n\nPrinted expanded tree\n");
    //     }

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
            string temp = writePath + "I" + to_string(run) + "/";
            filesystem::create_directories(temp.c_str());
            tree.printTree(temp.c_str(), insertionList.back());
            fprintf(stderr, "Printed tree to %s\n", temp.c_str());
        }
    }

    if (tree_meta.writeTree_ | tree_meta.writeJSON)
    {
        tree.printTreeJson(stdout);
    }

    // Recursively destroy all locks
    tree.destroyLocks();
    return clusters;
}

int do_secondary(treeFrame &frame)
{
    vector<size_t> clusters;
    string inputFile = args.input_arg;
    string outName = setArgs(args);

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
        return 0;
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

    // clusters = clusterSignaturesWombat_Frame<tree_type, seq_type>(seqs, signatureSize, seqCount, frame);
    fprintf(stderr, "writing output... to %s\n", outName.c_str());
    FILE *pFile = fopen(outName.c_str(), "w");
    outputClusters(pFile, clusters);

    return 0;
}


template <typename tree_type, typename signature_type>
vector<size_t> clusterSignaturesWombat(const vector<signature_type> &seqs, size_t signatureSize, size_t seqCount)
{
    vector<size_t> clusters(cap);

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

    //     tree.expandInitialTree(insertionList);
    //     if (tree_meta.writeTree_)
    //     {
    //         string temp = tree_meta.outputTreePath;
    //         temp = temp + "exp/";
    //         filesystem::create_directories(temp.c_str());
    //         tree.printTree(temp.c_str(), insertionList.back());
    //         fprintf(stderr, "Printed  to expanded tree\n");
    //         FILE *tFile = fopen((temp + "tree.json").c_str(), "w");
    //         tree.printTreeJson(tFile);
    //     }

    //     // return clusters;

    //     // createInitialTree(foo, insertionList, clusters, tree);
    //     // if (tree_meta.writeTree_)
    //     // {
    //     //     tree.printTree(tree_meta.outputTreePath, insertionList.back());
    //     //     fprintf(stderr, "\n\nPrinted expanded initial tree\n");
    //     //     tree.printTreeJson(stdout);
    //     // }

    //     tree.potential_sigs.clear();
    // #pragma omp parallel for
    //     for (size_t idx : foo)
    //     {
    //         size_t clus = tree.search_pre(idx);
    //         printMsg("\n found %zu at %zu\n", idx, clus);
    //         clusters[idx] = clus;
    //     }
    //     tree.updateTree();
    //     if (tree_meta.writeTree_)
    //     {
    //         string temp = tree_meta.outputTreePath;
    //         temp = temp + "frame_pre/";
    //         filesystem::create_directories(temp.c_str());
    //         tree.printTree(temp.c_str(), insertionList.back());
    //         fprintf(stderr, "Printed frame_pre\n");
    //         FILE *tFile = fopen((temp + "tree.json").c_str(), "w");
    //         tree.printTreeJson(tFile);
    //     }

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

    // Recursively destroy all locks
    tree.destroyLocks();
    return clusters;
}

int do_secondary()
{
    vector<size_t> clusters;
    string inputFile = args.input_arg;
    string outName = setArgs(args);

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
        return 0;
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

    // clusters = clusterSignaturesWombat<tree_type, seq_type>(seqs, signatureSize, seqCount);
    fprintf(stderr, "writing output... to %s\n", outName.c_str());
    FILE *pFile = fopen(outName.c_str(), "w");
    outputClusters(pFile, clusters);

    return 0;
}
