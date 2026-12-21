/*
 * HmmLikelihood
 * Likelihood of the 2 state HMM (state 0 = ROH, state 1 = non-ROH)
 *
 * Same model as forwardProbMissing() in Hmm.h and returns the same likelihood. The MCMC
 * evaluates it once per chain, hence what does not change from one chain to the next is
 * computed once: the number of segregating sites in each window is extracted in the
 * constructor and the emission probabilities are only computed for the numbers that are
 * observed in the data instead of every possible one between 0 and --maxss1M.
 *
 */

#ifndef HmmLikelihood_h
#define HmmLikelihood_h

#include <vector>

#include "Hmm.h"

using namespace std;

class HmmLikelihood{
private:
    typedef struct {
	int    idxCount;  //index in distinctCounts, -1 if the window is undefined
	double weight;    //fraction of defined sites in the window
	bool   chrBreak;
    } window;

    unsigned int   sizeChunk;
    vector<window> windows;
    vector<int>    distinctCounts;           //numbers of segregating sites found in the data
    vector<double> lgammaCountPlus1;         //log( count! )

    vector<double> logEmission[NBRSTATES];   //for each distinct count
    double         logStay;
    double         logSwitch;

public:
    HmmLikelihood(const vector<emissionUndef> & observed,
		  const unsigned int            sizeChunk_,
		  const unsigned char           useminmidmax,
		  const int                     minSegSitesPerChunk,
		  const int                     maxSegSitesPerChunk);

    //same emission probabilities as HmmState::setH(), setNrwPerSizeChunk() and recomputeProbs()
    void setEmission(const int state,const long double h,const unsigned int nrwPerSizeChunk);

    //same as Hmm::setTransprob()
    void setTransprob(const long double pTrans);

    //log-likelihood, forward algorithm
    double logLikelihood() const;
};

#endif
