
// There are two kinds of ktree nodes- branch nodes and leaf nodes
// Both contain a signature matrix, plus their own signature
// (the root node signature does not matter and can be blank)
// Branch nodes then contain 'order' links to other nodes
// Leaf nodes do not.
// However, as leaf nodes may become branch nodes, we allocate
// the space anyway.
// As the space to be used is determined at runtime, we use
// parallel arrays, not structs

#ifndef INCLUDE_SEC_TREE_HPP
#define INCLUDE_SEC_TREE_HPP
#include "tidy_tree.hpp"

typedef seq_type s_type_sec;
typedef seq_type const_s_type_sec;
typedef vector<seq_type> sVec_type_sec;

sVec_type_sec createRandomSigs_sec(vector<seq_type> &sigs, size_t signatureSize, size_t clusterCount, size_t s)
{
    unsigned seed = s;

    // find the smallest windows count
    size_t winNum = sigs[0].size();
    for (s_type_sec matrix : sigs)
    {
        if (matrix.size() < winNum)
        {
            winNum = matrix.size();
        }
    }

    s_type_sec randomSig(winNum);

    sVec_type_sec clusterSigs(clusterCount);
    for (size_t i = 0; i < clusterCount; i++)
    {
        default_random_engine rng(seed + (i + 1) * 100);
        uniform_int_distribution<size_t> dist(0, sigs.size() - 1);
        for (size_t w = 0; w < winNum; w++)
        {
            size_t s = dist(rng);
            randomSig[w] = sigs[s][w];
        }
        clusterSigs[i] = randomSig;
    }

    return clusterSigs;
}

s_type_sec createMeanSig_sec(sVec_type_sec clusterSigs, size_t signatureSize)
{
    s_type_sec meanSig;
    if (clusterSigs.size() == 0)
    {
        return meanSig;
    }
    // find the smallest windows count
    size_t winNum = clusterSigs[0].size();
    for (s_type_sec matrix : clusterSigs)
    {
        if (matrix.size() < winNum)
        {
            winNum = matrix.size();
        }
    }
    vector<vector<size_t>> counters;
    for (size_t w = 0; w < winNum; w++)
    {
        vector<size_t> counter(signatureSize * bits_per_char);
        counters.push_back(counter);

        // vector<cell_type> temp(signatureSize * bits_per_char);
        // meanSig.push_back(temp);
        meanSig.push_back(clusterSigs[0][w]);
    }

    for (s_type_sec signatureData : clusterSigs)
    {
        for (size_t w = 0; w < winNum; w++)
        {
            for (size_t i = 0; i < signatureSize; i++)
            {
                for (int n = 0; n < bits_per_char; n++)
                {
                    if ((signatureData[w][i] >> n) & 1)
                    {
                        counters[w][i * bits_per_char + n]++;
                    }
                }
            }
        }
    }
    // s_type_sec randSig = createRandomSigs(clusterSigs, 1, 0)[0];
    // s_type_sec randSig = clusterSigs[0];

    size_t d = 0;
    for (size_t w = 0; w < winNum; w++)
    {
        vector<size_t> counter = counters[w];
        for (int i = 0; i < counter.size(); i++)
        {
            // make it upperbound
            if (counter[i] >= (clusterSigs.size() + 1) / 2)
            {
                meanSig[w][i / bits_per_char] |= (cell_type)1 << (i % bits_per_char);
                d++;
            }
        }

        // size_t minSeqLength = countSingleSetBits(clusterSigs[0][w], signatureSize);
        // if (d < minSeqLength)
        // {
        //     // fprintf(stderr, "d: %zu, min %zu", d, minSeqLength);
        //     // fprintf(stderr, ", rand %zu", countSingleSetBits(randSig[w]));
        //     meanSig[w] = doSingleUnion(meanSig[w], randSig[w], signatureSize);
        //     // fprintf(stderr, ">>> %zu\n", countSingleSetBits(meanSig[w]));
        // }
    }
    return meanSig;
}

// Derived class
class sec_tree : public tidy_tree<s_type_sec, const_s_type_sec, sVec_type_sec>
{
public:
    using tidy_tree::tidy_tree;

    inline void resizeMeans()
    {
        means.resize(capacity);
    }

    const_s_type_sec getSeq(size_t i)
    {
        return seqs[i];
    }

    const_s_type_sec getSeq(sVec_type_sec temp_seqs, size_t i)
    {
        return temp_seqs[i];
    }

    s_type_sec getMeanSig(size_t node) { return means[node]; }

    void dbgprintMeanSig(size_t node)
    {
        fprintf(stderr, "=========== node %zu ===========\n", node);
        dbgPrintSignatureIdx(stderr, getMeanSig(node), signatureSize);
        fprintf(stderr, "======================\n");
    }

    void dbgrintMatrix(size_t node)
    {
        size_t i = 0;
        vector<size_t> candidates = seqIDs[node];
        string nType = "seq";
        if (nodeType[node] > LEAF_T)
        {
            candidates = childLinks[node];
            nType = "child";
        }
        
        for (s_type_sec signature : matrices[node])
        {
            fprintf(stderr, "=========== %s %zu ===========\n", nType.c_str(), candidates[i]);
            dbgPrintSignatureIdx(stderr, signature, signatureSize);
            fprintf(stderr, "======================\n");
            i++;
        }
    }

    void dbgprintSeq(size_t id)
    {
        fprintf(stderr, "=========== seq %zu ===========\n", id);
        dbgPrintSignatureIdx(stderr, getSeq(id), signatureSize);
        fprintf(stderr, "======================\n");
    }

    // check if first child of branch is a singleton
    inline bool isSingleton(size_t child)
    {
        return matrices[child].size() == 1;
    }

    inline size_t getSeqCount(size_t child) { return matrices[child].size(); }

    inline size_t getMatrixCount(size_t node)
    {
        return matrices[node].size();
    }

    void testNode(size_t node)
    {
        fprintf(stderr, "testNode node %zu type %d\n", node, nodeType[node]);
        dbgPrintSignatureIdx(stderr, getMeanSig(node), signatureSize);
    }

    void testing(size_t node)
    {
        fprintf(stderr, "testing node %zu type %d\n", node, nodeType[node]);
        dbgPrintSignatureIdx(stderr, getMeanSig(node), signatureSize);
    }

    void delSigFromMatrix(size_t node, size_t idx)
    {
        removeVecIdx(matrices[node], idx);
    }

    const_s_type_sec readInput(const char *inputFile)
    {
        return readPartitionBF(inputFile, signatureSize)[0];
    }

    void readNodeSig(size_t parent, size_t child, const char *binFile)
    {
        const_s_type_sec signature = readPartitionBF(binFile, signatureSize)[0];

        updateMeanSig(child, signature);
        addSigToMatrix(parent, signature);
    }

    void printSignature(ostream &wf, size_t node)
    {
        s_type_sec mean = getMeanSig(node);
        // fprintf(stderr, ">>%zu\n", node);
        // toBinaryIdx(stderr, mean);
        for (auto window : mean)
        {
            for (size_t i = 0; i < signatureSize; i++)
            {
                wf.write(reinterpret_cast<const char *>(&window[0] + i), sizeof(cell_type));
            }
        }

        // print end flag
        cell_type temp = 0;
        for (size_t i = 0; i < signatureSize; i++)
        {
            wf.write(reinterpret_cast<const char *>(&temp), sizeof(cell_type));
        }
    }

    void countTreeSizeWrap(size_t &acc_cnt, size_t &acc_size, size_t node)
    {
        s_type_sec mean = getMeanSig(node);
        acc_size += mean.size();
        acc_cnt++;
        for (size_t child : childLinks[node])
        {
            countTreeSizeWrap(acc_cnt, acc_size, child);
        }
    }

    void countTreeSize(size_t &acc_cnt, size_t &acc_size, size_t node = 0)
    {
        countTreeSizeWrap(acc_cnt, acc_size, node);
        acc_size = acc_size * signatureSize;
    }

    void countLeavesSize(size_t &acc_cnt, size_t &acc_size, size_t node = 0)
    {
        all_leaves.clear();
        getAllBottom();
        acc_cnt = all_leaves.size();
        for (size_t child : all_leaves)
        {
            s_type_sec mean = getMeanSig(child);
            acc_size += mean.size();
        }
        acc_size = acc_size * signatureSize;
    }

    void updateMeanSig(size_t node, const_s_type_sec signature)
    {
        means[node] = signature;
    }

    void addSigToMatrix(size_t node, const_s_type_sec signature)
    {
        matrices[node].push_back(signature);
    }

    double calcSimilarityWrap(s_type_sec a, s_type_sec b)
    {
        if (calcMethod == 5)
        {
            double coverage = 0, score = 0;
            std::tie(coverage, score) = calcANI(a, b, signatureSize);
            if (coverage == 0)
            {
                return score * split_threshold;
            }
            else
            {
                return score * coverage;
            }
        }
        return calcSimilarity(a, b, signatureSize, calcMethod);
    }

    double calcOverlapWrap(s_type_sec a, s_type_sec b)
    {
        return calcOverlap(a, b, signatureSize);
    }

    //?
    double calcSimilaritySigToNode(size_t node, sVec_type_sec signatures, size_t i)
    {
        return calcSimilarityWrap(means[node], signatures[i]);
    }

    sVec_type_sec createNodeRandomSigs(size_t node, size_t clusterCount, size_t s)
    {
        return createRandomSigs_sec(matrices[node], signatureSize, clusterCount, s);
    }

    sVec_type_sec createRandomSigs_candidates(vector<size_t> candidates, size_t clusterCount, size_t s)
    {
        sVec_type_sec temp_matrix;
        for (size_t child : candidates)
        {
            temp_matrix.push_back(getMeanSig(child));
        }
        return createRandomSigs_sec(temp_matrix, signatureSize, clusterCount, s);
    }

    // sVec_type_sec createNodeRandomSigs(size_t node, size_t clusterCount, size_t s)
    // {
    //     // unsigned seed = chrono::system_clock::now().time_since_epoch().count();
    //     unsigned seed = s;
    //     if (seed == 0)
    //     {
    //         seed = chrono::system_clock::now().time_since_epoch().count();
    //     }

    //     // find the smallest windows count
    //     vector<size_t> children = childLinks[node];
    //     size_t winNum = means[children[0]].size();
    //     for (size_t child : children)
    //     {
    //         s_type_sec matrix = means[child];
    //         if (matrix.size() < winNum)
    //         {
    //             winNum = matrix.size();
    //         }
    //     }

    //     s_type_sec randomSig(winNum); // = means[children[dist(rng)]];randomSig.resize(winNum);

    //     sVec_type_sec clusterSigs(clusterCount);
    //     for (size_t i = 0; i < clusterCount; i++)
    //     {
    //         default_random_engine rng(seed + (i + 1) * 100);
    //         uniform_int_distribution<size_t> dist(0, children.size() - 1);
    //         for (size_t w = 0; w < winNum; w++)
    //         {
    //             size_t s = dist(rng);
    //             randomSig[w] = means[children[s]][w];
    //         }
    //         clusterSigs[i] = randomSig;
    //     }

    //     return clusterSigs;
    // }

    inline sVec_type_sec getNonAmbiMatrix(size_t node)
    {
        sVec_type_sec temp_matrix;
        for (size_t child : childLinks[node])
        {
            if (nodeType[child] != AMBI_T)
            {
                temp_matrix.push_back(getMeanSig(child));
            }
        }

        return temp_matrix;
    }

    // ///???
    // // union mean of children
    // inline int updateNodeMean(size_t node)
    // {
    //     if (nodeType[node] == ROOT_T)
    //     {
    //         const_s_type_sec meanSig = getMeanSig(childLinks[node][0]);

    //         for (size_t child : childLinks[node])
    //         {
    //             meanSig = doUnion(meanSig, getMeanSig(child));
    //         }
    //         updateMeanSig(node, meanSig);
    //     }
    //     else if (nodeType[node] >= BRANCH_T)
    //     {
    //         updateMeanSig(node, createMeanSig(getNonAmbiMatrix(node)));
    //     }
    //     else
    //     {
    //         updateMeanSig(node, createMeanSig(matrices[node]));
    //     }
    //     updatePriority(node);
    //     return updateMatrixIdx(node);
    // }

    inline int updateMatrixIdx(size_t node)
    {
        int idx = getNodeIdx(node);
        size_t parent = parentLinks[node];
        if (idx == -1)
        {
            fprintf(stderr, "ERROR: updateMatrixIdx cant find node %zu from parent %zu\n", node, parent);
            return idx;
        }
        matrices[parent][idx] = getMeanSig(node);
        return idx;
    }

    ///???
    // union mean of children
    inline void updateNodeMean(size_t node)
    {
        if (nodeType[node] == ROOT_T)
        {
            const_s_type_sec meanSig = getMeanSig(childLinks[node][0]);

            for (size_t child : childLinks[node])
            {
                meanSig = doUnion(meanSig, getMeanSig(child), signatureSize);
            }
            updateMeanSig(node, meanSig);
        }
        else if (nodeType[node] >= BRANCH_T)
        {
            updateMeanSig(node, createMeanSig_sec(getNonAmbiMatrix(node), signatureSize));
        }
        else
        {
            updateMeanSig(node, createMeanSig_sec(matrices[node], signatureSize));
        }
        updatePriority(node);
    }

    // inline void updateMatrixIdx(size_t parent, size_t idx, size_t node)
    // {
    //     matrices[parent][idx] = getMeanSig(node);
    // }

    //?
    inline double calcAvgSim(sVec_type_sec temp_matrix)
    {
        if (temp_matrix.size() <= 1)
        {
            return 0;
        }

        double sumDistance = 0;
        s_type_sec meanSig = createMeanSig_sec(temp_matrix, signatureSize);

        for (s_type_sec signature : temp_matrix)
        {
            double distance = calcSimilarityWrap(meanSig, signature); //?
            sumDistance += distance;
        }

        return sumDistance / temp_matrix.size();
    }

    inline double calcNodeAvgSim(size_t node)
    {
        sVec_type_sec temp_matrix = matrices[node];
        if (nodeType[node] >= BRANCH_T)
        {
            temp_matrix = getNonAmbiMatrix(node);
        }

        if (temp_matrix.size() <= 1)
        {
            return 0;
        }

        double sumDistance = 0;
        s_type_sec meanSig = getMeanSig(node);

        for (s_type_sec signature : temp_matrix)
        {
            double distance = calcSimilarityWrap(meanSig, signature); //?
            sumDistance += distance;
        }

        return sumDistance / temp_matrix.size();
    }

    void clearMean(size_t node)
    {
        means[node].clear();
    }

    void printNodeDistance(FILE *stream, sVec_type_sec seqs, vector<size_t> &clusters)
    {
        fprintf(stream, "seq_id,clu,HD\n");
        for (size_t i = 0; i < clusters.size(); i++)
        {
            size_t tnode = clusters[i];
            double distance = calcHD(getMeanSig(tnode), seqs[i], signatureSize);
            fprintf(stream, "%zu,%zu,%.4f\n", i, tnode, distance);
        }
    }

    double calcSimilarityWrap_force(s_type_sec a, s_type_sec b)
    {
        return calcSimilarity(a, b, signatureSize, 1);
    }

    inline size_t findBestRoot_force(s_type_sec signature, size_t node)
    {
        double max_similarity = 0;
        size_t best_root = node;
        vector<size_t> children = separateRootChildren(node)[0];

        if (children.size() == 0)
        {
            return node;
        }

        for (size_t child : children)
        {
            double similarity = calcSimilarityWrap_force(getMeanSig(child), signature);
            if (similarity > max_similarity)
            {
                max_similarity = similarity;
                best_root = child;
            }
        }

        if (best_root == node)
        {
            best_root = children[0];
        }
        return best_root;
    }

    inline void searchBestWrap_force(s_type_sec signature, size_t node, size_t &dest, double &max_similarity)
    {
        vector<vector<size_t>> children = separateRootChildren(node);

        // do non Root
        if (children[1].size() != 0)
        {
            size_t candidate = searchBestNonRoot(signature, children[1]);
            double similarity = calcSimilarityWrap_force(getMeanSig(candidate), signature);
            if (similarity >= max_similarity)
            {
                max_similarity = similarity;
                dest = candidate;
            }
        }

        size_t best_root = findBestRoot_force(signature, node);
        if (best_root != node)
        {
            searchBestWrap_force(signature, best_root, dest, max_similarity);
        }
    }
};

#endif