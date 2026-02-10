#ifndef INCLUDE_DISTANCE_HPP
#define INCLUDE_DISTANCE_HPP

#include <vector>
#include "bloom_filter.hpp"

typedef vector<vector<cell_type> > seq_type;
// typedef size_t distance_type;
typedef double distance_type;

double split_threshold = 1;
double stay_threshold = 0;
double split_node_threshold;

size_t minimiser_match_threshold = 2;
using namespace std;

enum
{
    STAY_F = 0,
    SPLIT_F = 1,
    NN_LEAVE_F = 2,
    NN_BRANCH_F = 3,
    NN_F = 4
};

void toBinaryIdx(FILE *stream, vector<cell_type> sig, size_t signatureSize)
{
    for (int i = 0; i < signatureSize; i++)
    {
        toBinaryIdxCell(stream, sig[i], i * bits_per_char);
    }
    fprintf(stream, "\n");
}

void toBinaryIdx(FILE *stream, const cell_type *sig, size_t signatureSize)
{
    for (int i = 0; i < signatureSize; i++)
    {
        toBinaryIdxCell(stream, *(sig + i), i * bits_per_char);
    }
    fprintf(stream, "\n");
}

void toBinary(FILE *stream, cell_type *sig, size_t signatureSize)
{
    //   fprintf(stderr, "%p: ", sig);
    for (size_t i = 0; i < signatureSize; i++)
    {
        int binary[bits_per_char];
        for (int n = 0; n < bits_per_char; n++)
            binary[bits_per_char - 1 - n] = (*(sig + i) >> n) & 1;

        for (int n = 0; n < bits_per_char; n++)
            fprintf(stream, "%d", binary[n]);
    }
    fprintf(stream, "\n");
}

// print each window in one line
void dbgPrintSignature(FILE *stream, seq_type seq, size_t signatureSize)
{
    for (auto window : seq)
    {
        toBinary(stream, &window[0], signatureSize);
    }
    fprintf(stream, "\n");
}

void dbgPrintSignatureIdx(FILE *stream, seq_type seq, size_t signatureSize)
{
    for (auto window : seq)
    {
        toBinaryIdx(stream, window, signatureSize);
    }
    fprintf(stream, "\n");
}

size_t countSingleSetBits(vector<cell_type> seq, size_t signatureSize)
{
    size_t c = 0;
    for (size_t i = 0; i < signatureSize; i++)
    {
        c += __builtin_popcountll(seq[i]);
    }
    return c;
}

size_t countSingleMinSetBits(vector<cell_type> a, vector<cell_type> b, size_t signatureSize)
{
    size_t c1 = 0;
    size_t c2 = 0;
    for (size_t i = 0; i < signatureSize; i++)
    {
        c1 += __builtin_popcountll(a[i]);
        c2 += __builtin_popcountll(b[i]);
    }
    return std::min(c1, c2);
}

size_t countSetBits(seq_type seq, size_t signatureSize)
{
    size_t c = 0;
    // treat tail subseq as mismatch
    for (int w = 0; w < seq.size(); w++)
    {
        for (size_t i = 0; i < signatureSize; i++)
        {
            c += __builtin_popcountll(seq[w][i]);
        }
    }
    return c;
}

size_t calcHDWrap(seq_type shorter, seq_type longer, size_t signatureSize)
{
    size_t c = 0;
    // treat tail subseq as mismatch
    for (int w = 0; w < shorter.size(); w++)
    {
        for (size_t i = 0; i < signatureSize; i++)
        {
            c += __builtin_popcountll(shorter[w][i] ^ longer[w][i]);
        }
    }
    // treat tail subseq as mismatch
    for (int w = shorter.size(); w < longer.size(); w++)
    {
        for (size_t i = 0; i < signatureSize; i++)
        {
            c += __builtin_popcountll(longer[w][i]);
        }
    }
    return c;
}

size_t calcHD(const cell_type *a, const cell_type *b, size_t signatureSize)
{
    return calcHDBF(a, b, signatureSize);
}

size_t calcHD(seq_type a, seq_type b, size_t signatureSize)
{
    if (a.size() < b.size())
    {
        return calcHDWrap(a, b, signatureSize);
    }
    else
    {
        return calcHDWrap(b, a, signatureSize);
    }
}

size_t calcSingleInter(vector<cell_type> a, vector<cell_type> b, size_t signatureSize)
{
    size_t c = 0;
    for (size_t i = 0; i < signatureSize; i++)
    {
        c += __builtin_popcountll(a[i] & b[i]);
    }
    return c;
}

size_t calcSingleUnion(vector<cell_type> a, vector<cell_type> b, size_t signatureSize)
{
    size_t c = 0;
    for (size_t i = 0; i < signatureSize; i++)
    {
        c += __builtin_popcountll(a[i] | b[i]);
    }
    return c;
}

size_t calcInter(seq_type a, seq_type b, size_t signatureSize)
{
    size_t c = 0;
    // treat tail subseq as mismatch
    for (int w = 0; w < min(a.size(), b.size()); w++)
    {
        c += calcSingleInter(a[w], b[w], signatureSize);
    }
    return c;
}

size_t calcUnion(seq_type a, seq_type b, size_t signatureSize)
{
    size_t c = 0;
    seq_type shorter;
    seq_type longer;
    if (a.size() > b.size())
    {
        longer = a;
        shorter = b;
    }
    else
    {
        longer = b;
        shorter = a;
    }
    // treat tail subseq as mismatch
    for (int w = 0; w < shorter.size(); w++)
    {
        c += calcSingleUnion(longer[w], shorter[w], signatureSize);
    }

    for (int w = shorter.size(); w < longer.size(); w++)
    {
        for (size_t i = 0; i < signatureSize; i++)
        {
            c += __builtin_popcountll(longer[w][i]);
        }
    }
    return c;
}

// matching window pair must have at least t minimisers in common
// return frequency of matching window
double calcMatchingWindows(seq_type a, seq_type b, size_t signatureSize)
{
    double match = 0;
    // treat tail subseq as mismatch
    for (int w = 0; w < min(a.size(), b.size()); w++)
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
    }
    return match / max(a.size(), b.size());
}

double calcAvgSimilarity_sec(seq_type a, seq_type b, size_t signatureSize)
{
    double match = 0;
    size_t winNum = min(a.size(), b.size());
    if (winNum == 0)
    {
        return 0;
    }

    for (int w = 0; w < winNum; w++)
    {
        double u = countSingleMinSetBits(a[w], b[w], signatureSize);
        if (u > 0)
        {
            match += calcSingleInter(a[w], b[w], signatureSize) / u;
        }
        // else
        // {
        //     match++;
        // }
    }

    return (match / winNum);
}

//?
double calcMatchingMinimisers(seq_type a, seq_type b, size_t signatureSize)
{
    double size = min(countSetBits(a, signatureSize), countSetBits(b, signatureSize));
    return calcInter(a, b, signatureSize) / size;
}

double calcJaccard(seq_type a, seq_type b, size_t signatureSize)
{
    // return calcInter(a, b) * 1.0 / calcUnion(a, b);

    // calc jaccard per window then average, assume extra windows has 0 jaccard similarity
    double jaccard = 0;
    // treat tail subseq as mismatch
    for (int w = 0; w < min(a.size(), b.size()); w++)
    {
        size_t inter_ = calcSingleInter(a[w], b[w], signatureSize);
        size_t union_ = calcSingleUnion(a[w], b[w], signatureSize);
        // fprintf(stderr, "%zu,%zu\n", inter_, union_);
        jaccard += inter_ * 1.0 / union_;
    }

    return jaccard / max(a.size(), b.size());
}

double calcJaccardLocalWrap(seq_type shorter, seq_type longer, size_t signatureSize)
{
    // slide the shorter seq to find starting point
    size_t start = 0;
    // for (start = 0; start < shorter.size(); start++)
    // {
    //     if (calcSingleInter(shorter[start], longer[start]) >= stay_threshold)
    //     {
    //         break;
    //     }
    // }

    // // align from front
    // if (start == shorter.size())
    // {
    //     start = 0;
    // }
    double jaccard = 0;
    // treat tail subseq as mismatch
    for (int w = start; w < shorter.size(); w++)
    {
        size_t inter_ = calcSingleInter(shorter[w], longer[w], signatureSize);
        size_t union_ = calcSingleUnion(shorter[w], longer[w], signatureSize);
        jaccard += inter_ * 1.0 / union_;
    }

    return jaccard / (shorter.size() - start);
}

// if 1 seq is significantly shorter than the other one, cut start or tail of the longer seq
double calcJaccardLocal(seq_type a, seq_type b, size_t signatureSize)
{
    if (a.size() < b.size())
    {
        return calcJaccardLocalWrap(a, b, signatureSize);
    }
    else
    {
        return calcJaccardLocalWrap(b, a, signatureSize);
    }
}

seq_type getMinimiseSet(seq_type a, size_t signatureSize)
{
    seq_type output;
    if (a.size() > 0)
    {
        output.push_back(a[0]);
        for (int w = 1; w < a.size(); w++)
        {
            for (size_t i = 0; i < signatureSize; i++)
            {
                output[0][i] |= a[w][i];
            }
        }
    }
    return output;
}

double calcJaccardGlobal(seq_type a, seq_type b, size_t signatureSize)
{
    seq_type x = getMinimiseSet(a, signatureSize);
    seq_type y = getMinimiseSet(b, signatureSize);
    return calcInter(x, y, signatureSize) * 1.0 / calcUnion(x, y, signatureSize);
}

double calcJaccardGlobal_cell(vector<cell_type> a, vector<cell_type> b, size_t signatureSize)
{
    return calcSingleInter(a, b, signatureSize) * 1.0 / calcSingleUnion(a, b, signatureSize);
}

size_t calcPartitionBitsGlobal(seq_type a, seq_type b, size_t signatureSize)
{
    seq_type x = getMinimiseSet(a, signatureSize);
    seq_type y = getMinimiseSet(b, signatureSize);
    return calcInter(x, y, signatureSize);
}

/*
from first half of seq a
compare with every 10th window from seq b (starting from w1)
if JS > split threshold, continue to check for 5 more windows
return start if true
*/
pair<int, int> findStartWrap(seq_type a, seq_type b, size_t signatureSize)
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

pair<int, int> findStart(seq_type a, seq_type b, size_t signatureSize)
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
    std::tie(i, j) = findStartWrap(a, b, signatureSize);

    // try the other way round
    if (i == -1)
    {
        std::tie(j, i) = findStartWrap(b, a, signatureSize);
    }
    return {i, j};
}

/*
see findStart() to find the start of alignment
then calcJS for each window
only consider those with JS > split_threshold
return coverage and average JS
*/
pair<double, double> calcANI(seq_type s1, seq_type s2, size_t signatureSize)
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
    double maxScore = 0, maxCoverage = 0;

    // fprintf(stderr, ">>> %zu, %zu\n", aSize, bSize);
    // vector<size_t> loc = {0, winNum / 4, winNum / 2};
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

double calcAvgSimilarity_sec_best(seq_type a, seq_type b, size_t signatureSize)
{
    double score = calcAvgSimilarity_sec(a, b, signatureSize);
    if (score == 0)
    {
        score = calcJaccardGlobal(a, b, signatureSize);
    }
    return score * score;
}

void sec_method_print(size_t calcMethod)
{
    fprintf(stderr, "Calculating similarity using ");
    switch (calcMethod)
    {
    case 1:
        fprintf(stderr, "Jaccard Global\n");
        break;
    case 2:
        fprintf(stderr, "Jaccard Local\n");
        break;

    case 3:
        fprintf(stderr, "Matching windows\n");
        break;

    case 4:
        fprintf(stderr, "Matching windows or square of Jaccard Global\n");
        break;

    case 5:
        fprintf(stderr, "calcPrimSimilarity\n");
        break;

    default:
        fprintf(stderr, "ANI\n");
        break;
    }
}

double calcPrimSimilarity(seq_type a, seq_type b, size_t signatureSize)
{
    size_t c = 0;
    double u = std::min(countSetBits(a, signatureSize), countSetBits(b, signatureSize));

    for (int w = 0; w < std::min(a.size(), b.size()); w++)
    {
        for (size_t i = 0; i < signatureSize; i++)
        {
            c += __builtin_popcountll(a[w][i] & b[w][i]);
        }
    }

    double similarity = (double)c / u;
    return similarity;
}

// method, function
// 1 => jaccardGlobal
// 2 => jaccardLocal
// else matching windows
distance_type calcSimilarity(seq_type a, seq_type b, size_t signatureSize, size_t method = 0)
{
    // if (a.size() < b.size())
    // {
    //     return calcHD(a, b);
    // }
    // else
    // {
    //     return calcHD(b, a);
    // }

    // return calcInter(a, b);
    // return calcJaccard(a,b);
    switch (method)
    {
    case 1:
        return calcJaccardGlobal(a, b, signatureSize);
        break;
    case 2:
        return calcJaccardLocal(a, b, signatureSize);
        break;
    case 3:
        return calcAvgSimilarity_sec(a, b, signatureSize);
        break;
    case 4:
        return calcAvgSimilarity_sec_best(a, b, signatureSize);
        break;
    case 5:
        return calcPrimSimilarity(a, b, signatureSize);
        break;
    default:
        double coverage = 0, score = 0;
        std::tie(coverage, score) = calcANI(a, b, signatureSize);
        return score;

        break;
    }

    // return calcMatchingWindows(a, b);

    // normalised to density of b
    // return calcInter(a, b) * 1.0 / countSetBits(b);
}

// find the number of overlapping bits divide by the number of bits inthe refer_sig
double calcOverlap(seq_type query_sig, seq_type refer_sig, size_t signatureSize)
{
    seq_type x = getMinimiseSet(query_sig, signatureSize);
    seq_type y = getMinimiseSet(refer_sig, signatureSize);
    return calcInter(x, y, signatureSize) * 1.0 / countSetBits(y, signatureSize);
}

// find the number of overlapping bits divide by the number of bits inthe refer_sig
double calcOverlapSingle(vector<cell_type> query_sig, vector<cell_type> refer_sig, size_t signatureSize)
{
    return calcSingleInter(query_sig, refer_sig, signatureSize) * 1.0 / countSingleSetBits(refer_sig, signatureSize);
}

vector<cell_type> doSingleUnion(vector<cell_type> a, vector<cell_type> b, size_t signatureSize)
{
    vector<cell_type> c = a;
    for (size_t i = 0; i < signatureSize; i++)
    {
        c[i] = a[i] | b[i];
    }
    return c;
}

seq_type doUnion(seq_type a, seq_type b, size_t signatureSize)
{
    seq_type c;
    seq_type shorter;
    seq_type longer;
    if (a.size() > b.size())
    {
        longer = a;
        shorter = b;
    }
    else
    {
        longer = b;
        shorter = a;
    }
    // treat tail subseq as mismatch
    for (int w = 0; w < shorter.size(); w++)
    {
        c.push_back(doSingleUnion(longer[w], shorter[w], signatureSize));
    }

    for (int w = shorter.size(); w < longer.size(); w++)
    {
        c.push_back(longer[w]);
    }
    return c;
}

#endif