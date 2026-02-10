
// There are two kinds of ktree nodes- branch nodes and leaf nodes
// Both contain a signature matrix, plus their own signature
// (the root node signature does not matter and can be blank)
// Branch nodes then contain 'order' links to other nodes
// Leaf nodes do not.
// However, as leaf nodes may become branch nodes, we allocate
// the space anyway.
// As the space to be used is determined at runtime, we use
// parallel arrays, not structs

#ifndef INCLUDE_WOMBAT_TREE_HPP
#define INCLUDE_WOMBAT_TREE_HPP
#include "primary_tree.hpp"
#include "sec_tree.hpp"

template <typename helper_tree_type, typename helper_sig_type>
class wombat_tree
{
public:
    helper_tree_type helper_tree;
    sec_tree extend_tree;
    size_t lastNode = 0;
    size_t root = 0;
    omp_lock_t lock_sec;

    wombat_tree(size_t capacity, size_t signatureSize, vector<helper_sig_type> input_seqs)
    {
        helper_tree_type temp_tree(capacity, signatureSize, input_seqs);
        helper_tree = temp_tree;
        helper_tree.resizeMeans();
    }

    wombat_tree(size_t capacity,
                size_t signatureSize, vector<helper_sig_type> input_seqs,
                size_t signatureSize_sec, sVec_type_sec input_seqs_sec)
    {
        helper_tree_type temp_tree_h(capacity, signatureSize, input_seqs);
        helper_tree = temp_tree_h;
        helper_tree.resizeMeans();

        sec_tree temp_tree_s(capacity, signatureSize_sec, input_seqs_sec);
        extend_tree = temp_tree_s;
        extend_tree.resizeMeans();
    }

    void convertLeaves()
    {
        helper_tree.getAllBottom();

#pragma omp parallel for
        for (size_t leaf : helper_tree.all_leaves)
        {
            size_t i = 0;

            for (size_t idx : helper_tree.seqIDs[leaf])
            {
                extend_tree.matrices[leaf][i] = extend_tree.getSeq(idx);
                i++;
            }
        }
    }

    void checkTree(size_t node = 0)
    {
        for (size_t child : helper_tree.childLinks[node])
        {
            if (helper_tree.nodeType[child] > LEAF_T)
            {
                checkTree(child);
            }
            else
            {
                // seq_type a = helper_tree.getMeanSig(child);
                // seq_type b = extend_tree.getMeanSig(child);

                // fprintf(stderr, "%zu,  %zu, %zu, %.4f\n", child, countSetBits(a, helper_tree.signatureSize), countSetBits(b, extend_tree.signatureSize), helper_tree.calcSimilarityWrap(a, b));
            }
        }
    }

    void convertFromPrim(size_t lastNode)
    {
#pragma omp parallel for
        for (size_t i = 0; i < lastNode; i++)
        {
            size_t matrixSize = helper_tree.getMatrixCount(i);
            extend_tree.matrices[i].resize(matrixSize);
        }

        convertLeaves();
        extend_tree.updateTree();
        // checkTree();

        // // fprintf(stderr, "PRIM\n");
        // // printTreeJson(stderr);
        // // fprintf(stderr, "SEC\n");

        // fprintf(stderr, "var treeData = ");
        // printSubTreeJson(stderr, root);
        // fprintf(stderr, ";\n");
    }

    void reserve_sec(size_t lastNode = 0)
    {
        this->lastNode = lastNode;
        omp_init_lock(&lock_sec);
    }

    void updateTree()
    {
        helper_tree.updateTree();

        extend_tree.means.clear();
        extend_tree.matrices.clear();
        extend_tree.priority.clear();

        extend_tree.childLinks = helper_tree.childLinks;
        extend_tree.parentLinks = helper_tree.parentLinks;
        extend_tree.nodeType = helper_tree.nodeType;

        extend_tree.means.resize(partree_capacity);
        extend_tree.matrices.resize(partree_capacity);
        extend_tree.priority.resize(partree_capacity);

        convertFromPrim(lastNode);
    }

    void prepReinsert()
    {
        helper_tree.prepReinsert();
        extend_tree.prepReinsert();
    }

    // void searchLeaves_sec(const_s_type_sec signature, size_t &dest, double &max_similarity)
    // {
    //     vector<size_t> leaves;
    //     helper_tree.getAllBottom(leaves);

    //     for (size_t candidate : leaves)
    //     {
    //         double similarity = extend_tree.calcSimilarityWrap(extend_tree.getMeanSig(candidate), signature);
    //         // printMsg(" (%zu, %.2f) ", candidate, similarity);
    //         if (similarity >= max_similarity)
    //         {
    //             max_similarity = similarity;
    //             dest = candidate;
    //         }
    //     }
    //     // printMsg("\n>>>%zu\n", dest);
    // }

    inline size_t search_Reinsert_sec(const_s_type_sec signature, size_t ori_dest, double ori_sim, size_t node = 0)
    {
        size_t dest = 0;
        double max_similarity = 0;
        // extend_tree.searchAllWrap(signature, node, dest, max_similarity);
        extend_tree.searchBestWrap2(signature, node, dest, max_similarity);
        // searchLeaves_sec(signature, dest, max_similarity);
        // fprintf(stderr, "%zu,%.4f >> %zu,%.4f\n", ori_dest, ori_sim, dest, max_similarity);
        return dest;
    }

    size_t reinsert_sec(size_t idx)
    {
        auto signature = helper_tree.getSeq(idx);
        const_s_type_sec signature_sec = extend_tree.getSeq(idx);

        size_t node = 0;
        double max_similarity = 0;
        // extend_tree.searchBestWrap2(signature_sec, root, node, max_similarity);

        helper_tree.searchBestWrap2(signature, root, node, max_similarity);
        // if (max_similarity >= stay_threshold)
        // // // if (max_similarity < split_threshold)
        // {
        //     //     max_similarity = 0;

        //     //     node = search_Reinsert_sec(signature_sec, node, max_similarity);

        // }

        if (max_similarity >= stay_threshold)
        {
            size_t n = node;
            double s = max_similarity;
            vector<size_t> leaves = helper_tree.searchLeaves(signature);
            for (size_t candidate : leaves)
            {
                double similarity = extend_tree.calcSimilarityWrap(extend_tree.getMeanSig(candidate), signature_sec);
                if (similarity >= max_similarity)
                {
                    max_similarity = similarity;
                    node = candidate;
                }
            }
            // if (helper_tree.remap_vec.size() > 0)
            // {
            //     fprintf(stderr, "%zu,%zu,%.4f >> %zu,%.4f \n", idx, helper_tree.remap_vec[n], s, helper_tree.remap_vec[node], max_similarity);
            // }
        }


        omp_set_lock(&lock_sec);
        helper_tree.seqIDs[node].push_back(idx);
        helper_tree.addSigToMatrix(node, signature);
        omp_unset_lock(&lock_sec);
        return node;
    }
};

#endif