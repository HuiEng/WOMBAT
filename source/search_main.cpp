// int search_main(int argc, char *argv[]) { return 0; }
#include <random>
#include "tree_main_cmdline.hpp"
#include "primary_tree.hpp"
#include "cluster.hpp"

using namespace std;
static tree_main_cmdline args; // Command line switches and arguments

int search_main(int argc, char *argv[])
{
    args.parse(argc, argv);
    ios::sync_with_stdio(false); // No sync with stdio -> faster
    string inputFile = args.input_arg;
    string rawname = "";

    if (args.tag_given)
    {
        rawname = args.tag_arg;
    }
    else
    {
        size_t firstindex = inputFile.find_last_of("/") + 1;
        size_t lastindex = inputFile.find_last_of(".");
        rawname = inputFile.substr(firstindex, lastindex - firstindex);
    }

    if (!args.ground_given)
    {
        fprintf(stderr, ">>> Please provide ground truth file with -g {file}\n\n\n");
        return 0;
    }

    const char *groundTruthFile = args.ground_arg;
    string line;
    size_t i = 0, grp = 0;
    ifstream listStream(groundTruthFile);
    vector<size_t> groundTruth;
    while (getline(listStream, line))
    {
        sscanf(line.c_str(), "%zu,%zu", &i, &grp);
        groundTruth.push_back(grp);
    }
    size_t gt_size = groundTruth.size();
    if (gt_size == 0)
    {
        fprintf(stderr, ">>> Invalid ground truth file %s \n\n\n", groundTruthFile);
        return 0;
    }
    else
    {
        fprintf(stderr, ">>> Loaded %zu ground truth\n\n\n", gt_size);
    }

    // string r = "/data2/hui_keep/benchmark-raw/mbt_query/ground_truth/silva-gt.txt";
    // ifstream listStream_r(r.c_str());
    // vector<size_t> groundTruth_reference;
    // while (getline(listStream_r, line))
    // {
    //     sscanf(line.c_str(), "%zu,%zu", &i, &grp);
    //     groundTruth_reference.push_back(grp);
    // }

    vector<size_t> answers;
    args.split_threshold_given = true;
    setArgs(args);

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
    fprintf(stderr, "Loaded %zu reference seqs...signatureSize %zu\n", seqCount, signatureSize);

    primary_tree tree(partree_capacity, signatureSize, seqs);
    tree.resizeMeans();
    readTree(tree_meta.inputTreePath, tree);
    size_t leaves = loadSeqIDs(tree_meta.inputTreePath, tree);
    fprintf(stderr, "Loaded %zu leaves (& ambis)\n", leaves);

    vector<cell_type> query_seqs;
    size_t signatureSize_query = 0;
    size_t seqCount_query = 0;

    if (args.query_given)
    {
        
        string queryFile = args.query_arg;
        string queryFile2 = args.query_arg;
        int pos = queryFile.find(";") ;
        queryFile2.erase(0, pos+1);
        
        if (pos>=0){
            queryFile=queryFile.substr(0,pos);
        }

        signatureSize_query = readSignatures(queryFile, query_seqs);
        if (signatureSize_query != signatureSize)
        {
            fprintf(stderr, "signatureSize_query %zu != signatureSize %zu\n", signatureSize_query, signatureSize);
            return 0;
        }
        signatureWidth = signatureSize_query * sizeof(cell_type);
        seqCount_query = query_seqs.size() / signatureSize_query;
        fprintf(stderr, "Loaded %zu query seqs...signatureSize %zu\n", seqCount_query, signatureSize);
    }
    else
    {
        query_seqs = seqs;
    }

    if (cap == 0)
    {
        cap = min(seqCount, seqCount_query);
    }

    if (args.skip_arg)
    {
        fprintf(stderr, "printing summary\n");
        size_t TP = 0, FP = 0, FN = 0;

#pragma omp parallel for
        for (size_t q = 0; q < cap; q++)
        {
            size_t clus = tree.search_Reinsert(&query_seqs[q * signatureSize]);
            size_t truth = groundTruth[q];

            size_t tp_ = 0, fp_ = 0, result = 0;
            vector<size_t> candidates = tree.seqIDs[clus];

            for (size_t i : candidates)
            {
                double similarity = calcSimilarity(&query_seqs[q * signatureSize], &seqs[i * signatureSize], signatureSize);
                if (similarity >= stay_threshold)
                {
                    double max = countMinSetBits(&query_seqs[q * signatureSize], &seqs[i * signatureSize], signatureSize);
                    similarity = similarity / max;
                }
                if (similarity >= stay_threshold)
                {
                    // fprintf(pFile, "%zu,%zu,%zu,%.2f\n", q, clus, i, similarity);
                    if (groundTruth[i] == truth)
                    {
                        fprintf(stdout, "%zu,%zu,%zu,%.2f\n", q, clus, i, similarity);
                        tp_++;
                    }
                    else
                    {
                        fp_++;
                    }
                    result++;
                }

                // if (result > QUERY_LIMIT_)
                // {
                //     break;
                // }
            }

#pragma omp critical
            {

                if (result == 0)
                {
                    FN++;
                }
                else
                {
                    TP += tp_;
                    FP += fp_;
                }
            }
        }

        double precision = TP * 1.0 / (TP + FP);
        double recall = TP * 1.0 / (TP + FN);

        FILE *pFile = fopen((rawname + "_summ.txt").c_str(), "w");
        fprintf(pFile, "%s,%.4f,%.4f\n", rawname.c_str(), precision, recall);
    }
    else
    {

        FILE *pFile = fopen((rawname + ".txt").c_str(), "w");
        fprintf(pFile, "q_id,q_cluster,answer_id,similarity\n");

        for (size_t q = 0; q < cap; q++)
        {
            size_t clus = tree.search_Reinsert(&query_seqs[q * signatureSize]);
            size_t truth = groundTruth[q];

            size_t tp_ = 0, fp_ = 0, result = 0;
            vector<size_t> candidates = tree.seqIDs[clus];

            for (size_t i : candidates)
            {
                double similarity = calcSimilarity(&query_seqs[q * signatureSize], &seqs[i * signatureSize], signatureSize);
                if (similarity >= stay_threshold)
                {
                    double max = countMinSetBits(&query_seqs[q * signatureSize], &seqs[i * signatureSize], signatureSize);
                    similarity = similarity / max;
                }
                if (similarity >= stay_threshold)
                {
                    fprintf(pFile, "%zu,%zu,%zu,%.2f\n", q, clus, i, similarity);
                    result++;
                }

                // if (result > QUERY_LIMIT_)
                // {
                //     break;
                // }
            }
        }
    }

    return 0;
}