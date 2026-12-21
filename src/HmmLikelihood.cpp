/*
 * HmmLikelihood
 * see HmmLikelihood.h
 *
 */

#include "HmmLikelihood.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include <gsl/gsl_sf_gamma.h>

static const double logDoubleMin = log( numeric_limits<double>::min() );

// Returns log( exp(x)+exp(y) )
static inline double logSum(const double x,const double y){
    const double larger     = x > y ? x : y;
    const double difference = x > y ? y-x : x-y;
    if( !(difference > -40.0) ) //too small to change a double, also true if both are -inf
	return larger;
    return larger + log1p( exp(difference) );
}

HmmLikelihood::HmmLikelihood(const vector<emissionUndef> & observed,
			     const unsigned int            sizeChunk_,
			     const unsigned char           useminmidmax,
			     const int                     minSegSitesPerChunk,
			     const int                     maxSegSitesPerChunk){
    sizeChunk = sizeChunk_;
    windows.resize( observed.size() );

    vector<int> counts( observed.size() , -1 );
    for(size_t i=0;i<observed.size();i++){
	windows[i].idxCount = -1;
	windows[i].weight   = double(observed[i].weight);
	windows[i].chrBreak = observed[i].chrBreak;

	if(!observed[i].undef){
	    counts[i] = returnMinMidMax(useminmidmax,
					observed[i].hlow,
					observed[i].h,
					observed[i].hhigh,
					sizeChunk,
					minSegSitesPerChunk,
					maxSegSitesPerChunk);
	    distinctCounts.push_back( counts[i] );
	}
    }

    sort( distinctCounts.begin(), distinctCounts.end() );
    distinctCounts.erase( unique( distinctCounts.begin(), distinctCounts.end() ) , distinctCounts.end() );

    for(size_t i=0;i<observed.size();i++){
	if(!observed[i].undef)
	    windows[i].idxCount = int( lower_bound( distinctCounts.begin(), distinctCounts.end(), counts[i] ) - distinctCounts.begin() );
    }

    for(size_t c=0;c<distinctCounts.size();c++)
	lgammaCountPlus1.push_back( gsl_sf_lngamma( distinctCounts[c]+1.0 ) );

    for(int state=0;state<NBRSTATES;state++)
	logEmission[state].assign( distinctCounts.size() , 0.0 );

    logStay   = log(0.5);
    logSwitch = log(0.5);
}

void HmmLikelihood::setEmission(const int state,const long double h,const unsigned int nrwPerSizeChunk){
    const long double theta      = h/(1-h);
    const long double thetaScale = theta*(sizeChunk/nrwPerSizeChunk);
    const double      p          = double( 1/(1+thetaScale) );
    const double      n          = double( nrwPerSizeChunk );

    const double lgammaN         = gsl_sf_lngamma(n);
    const double nLogP           = n*log(p);
    const double log1MinusP      = log(1-p); //-inf if h=0

    for(size_t c=0;c<distinctCounts.size();c++){
	const int    count        = distinctCounts[c];
	const double logBinomial  = gsl_sf_lngamma(count+n) - lgammaN - lgammaCountPlus1[c];

	//a rate of zero is used to disable the ROH state (noROH in runHMM), NaN if count is zero
	double logProb            = logBinomial + nLogP + count*log1MinusP;

	//same lower bound as HmmState::recomputeProbs(), also for NaN
	if( !(logProb > logDoubleMin) )
	    logProb = logDoubleMin;
	logEmission[state][c]     = logProb;
    }
}

void HmmLikelihood::setTransprob(const long double pTrans){
    logStay   = double( logRobust(1-pTrans) );
    logSwitch = double( logRobust(  pTrans) );
}

double HmmLikelihood::logLikelihood() const{
    const double logStart = log( 1.0/double(NBRSTATES) );

    double f0=logStart; //ROH
    double f1=logStart; //non-ROH

    for(size_t i=0;i<windows.size();i++){
	const window & win = windows[i];

	if(i!=0){
	    if(win.chrBreak && win.idxCount!=-1){//start again on a new chromosome
		const double total = logSum(f0,f1);
		f0 = total + logStart;
		f1 = total + logStart;
	    }else{
		const double f0_ = logSum( f0+logStay   , f1+logSwitch );
		const double f1_ = logSum( f0+logSwitch , f1+logStay   );
		f0 = f0_;
		f1 = f1_;
	    }
	}

	if(win.idxCount!=-1){
	    f0 += win.weight*logEmission[0][win.idxCount];
	    f1 += win.weight*logEmission[1][win.idxCount];
	}
    }

    return logSum(f0,f1);
}
