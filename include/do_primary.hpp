#include <random>
#include "primary_tree.hpp"
#include "cluster.hpp"

typedef primary_tree primary_tree_type;
using namespace std;

int do_primary()
{
    vector<size_t> clusters;
    string inputFile = args.input_arg;
    args.single_arg = true;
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
    clusters = clusterSignatures<primary_tree_type, cell_type>(seqs, signatureSize, seqCount);
    fprintf(stderr, "writing output... to %s\n", outName.c_str());
    FILE *pFile = fopen(outName.c_str(), "w");
    outputClusters(pFile, clusters);


    return 0;
}
