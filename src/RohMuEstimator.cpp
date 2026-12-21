/*
 * RohMuEstimator
 * see RohMuEstimator.h
 *
 */

#include "RohMuEstimator.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include <gsl/gsl_sf_gamma.h>

#define EMMAXITERATIONS 1000
#define EMTOLERANCE     1.0e-7
#define SMIN            3.0     //same lower bound as runHMM()
#define PTRANSMIN       1.0e-6
#define PTRANSMAX       0.5

//the fit is not credible if the rates outside of ROHs vary so much that s is at its lower
//bound and if neighboring windows are not more likely to be in the same state
#define SMINREACHED     (SMIN*1.01)
#define PTRANSNOSEGMENT 0.3

typedef struct {
    double count;    //segregating sites in the window
    double weight;   //fraction of defined sites
    bool   undef;
    bool   chrBreak;
} rohMuWindow;

typedef struct {
    double mu0;   //expected number of segregating sites per window in a ROH
    double mu1;   //same outside of ROHs
    double s;
    double pTrans;
} rohMuParameters;

static inline double logSum(const double x,const double y){
    const double larger     = x > y ? x : y;
    const double difference = x > y ? y-x : x-y;
    if( !(difference > -40.0) )
	return larger;
    return larger + log1p( exp(difference) );
}

//log of the negative binomial with mean mu and size s, without the count! term which does
//not depend on the parameters
static inline double logNegBinomial(const double count,const double mu,const double s,const double lgammaS){
    return gsl_sf_lngamma(count+s) - lgammaS + count*log(mu/(mu+s)) - s*log1p(mu/s);
}

static double limit(const double x,const double lower,const double upper){
    return min( max(x,lower) , upper );
}

//Part of the expected log-likelihood which depends on s
static double expectedLogLikelihoodS(const vector<rohMuWindow> & windows,
				     const vector<double>      & pROH,
				     const double                priorCount,
				     const double                mu0,
				     const double                mu1,
				     const double                s){
    const double lgammaS = gsl_sf_lngamma(s);
    const double p0      = log(mu0/(mu0+s));
    const double p1      = log(mu1/(mu1+s));
    const double q0      = s*log1p(mu0/s);
    const double q1      = s*log1p(mu1/s);

    double sum = gsl_sf_lngamma(priorCount+s) - lgammaS + priorCount*p0 - q0;
    for(size_t i=0;i<windows.size();i++){
	if(windows[i].undef)
	    continue;
	sum += windows[i].weight*( gsl_sf_lngamma(windows[i].count+s) - lgammaS
				   +      pROH[i] *(windows[i].count*p0 - q0)
				   + (1.0-pROH[i])*(windows[i].count*p1 - q1) );
    }
    return sum;
}

//golden-section search for the s with the highest expected log-likelihood, on a log scale
static double maximizeS(const vector<rohMuWindow> & windows,
			const vector<double>      & pROH,
			const double                priorCount,
			const double                mu0,
			const double                mu1,
			const double                sCurrent,
			const double                sMax){
    const double ratio = 0.5*(sqrt(5.0)-1.0);
    double left   = log( max(SMIN , sCurrent/4.0) );
    double right  = log( min(sMax , sCurrent*4.0) );
    double x1     = right - ratio*(right-left);
    double x2     = left  + ratio*(right-left);
    double f1     = expectedLogLikelihoodS(windows,pROH,priorCount,mu0,mu1,exp(x1));
    double f2     = expectedLogLikelihoodS(windows,pROH,priorCount,mu0,mu1,exp(x2));

    while( (right-left) > 1.0e-3 ){
	if(f1<f2){
	    left  = x1;  x1 = x2;  f1 = f2;
	    x2    = left  + ratio*(right-left);
	    f2    = expectedLogLikelihoodS(windows,pROH,priorCount,mu0,mu1,exp(x2));
	}else{
	    right = x2;  x2 = x1;  f2 = f1;
	    x1    = right - ratio*(right-left);
	    f1    = expectedLogLikelihoodS(windows,pROH,priorCount,mu0,mu1,exp(x1));
	}
    }

    const double sNew = exp( (left+right)/2.0 );
    //never go down, EM would no longer be guaranteed to increase the likelihood
    if( expectedLogLikelihoodS(windows,pROH,priorCount,mu0,mu1,sNew) >
	expectedLogLikelihoodS(windows,pROH,priorCount,mu0,mu1,sCurrent) )
	return sNew;
    return sCurrent;
}

//Forward-backward. Returns the log-likelihood times the prior, computes the posterior probability
//of being in a ROH for each window as well as the expected number of transitions
static double expectation(const vector<rohMuWindow> & windows,
			  const rohMuParameters     & par,
			  const double                priorCount,
			  vector<double>            & pROH,
			  double                    & switches,
			  double                    & transitions){
    const size_t n         = windows.size();
    const double logStart  = log(0.5);
    const double logStay   = log1p(-1.0*par.pTrans);
    const double logSwitch = log(par.pTrans);
    const double lgammaS   = gsl_sf_lngamma(par.s);

    vector<double> e0(n,0.0), e1(n,0.0), f0(n), f1(n), b0(n), b1(n);
    for(size_t i=0;i<n;i++){
	if(!windows[i].undef){
	    e0[i] = windows[i].weight*logNegBinomial(windows[i].count,par.mu0,par.s,lgammaS);
	    e1[i] = windows[i].weight*logNegBinomial(windows[i].count,par.mu1,par.s,lgammaS);
	}
    }

    f0[0] = logStart+e0[0];
    f1[0] = logStart+e1[0];
    for(size_t i=1;i<n;i++){
	if(windows[i].chrBreak && !windows[i].undef){ //same condition as forwardProbMissing()
	    const double total = logSum(f0[i-1],f1[i-1]);
	    f0[i] = total+logStart+e0[i];
	    f1[i] = total+logStart+e1[i];
	}else{
	    f0[i] = logSum( f0[i-1]+logStay   , f1[i-1]+logSwitch )+e0[i];
	    f1[i] = logSum( f0[i-1]+logSwitch , f1[i-1]+logStay   )+e1[i];
	}
    }
    const double llik = logSum(f0[n-1],f1[n-1]);

    b0[n-1]     = 0.0;
    b1[n-1]     = 0.0;
    switches    = 0.0;
    transitions = 0.0;
    for(size_t i=n-1;i>0;i--){
	const double next0 = e0[i]+b0[i];
	const double next1 = e1[i]+b1[i];
	if(windows[i].chrBreak && !windows[i].undef){
	    b0[i-1] = logStart+logSum(next0,next1);
	    b1[i-1] = b0[i-1];
	}else{
	    b0[i-1] = logSum( logStay  +next0 , logSwitch+next1 );
	    b1[i-1] = logSum( logSwitch+next0 , logStay  +next1 );
	    switches    += exp( f0[i-1]+logSwitch+next1-llik ) + exp( f1[i-1]+logSwitch+next0-llik );
	    transitions += 1.0;
	}
    }

    for(size_t i=0;i<n;i++)
	pROH[i] = limit( exp( f0[i]+b0[i]-llik ) , 0.0 , 1.0 );

    return llik + logNegBinomial(priorCount,par.mu0,par.s,lgammaS);
}

rohMuEstimate estimateRohMu(const vector<emissionUndef> & observed,
			    const unsigned int            sizeChunk,
			    const double                  rohmuDefault,
			    const double                  rohmuMax,
			    const double                  hMin,
			    const double                  hMax){
    const double size       = double(sizeChunk);
    const double priorCount = rohmuDefault*size;
    const double mu0Min     = priorCount;
    const double mu0Max     = rohmuMax*size;
    const double sMax       = size;

    rohMuEstimate toReturn;
    toReturn.rohmu          = rohmuDefault;
    toReturn.status         = ROHMUISDEFAULT;
    toReturn.rohmuFit       = rohmuDefault;
    toReturn.h              = hMin;
    toReturn.s              = 0.0;
    toReturn.pTrans         = 0.0;
    toReturn.rohWindows     = 0.0;
    toReturn.definedWindows = 0.0;

    vector<rohMuWindow> windows;
    vector<double>      countsAbove; //windows which are unlikely to be in ROHs
    for(size_t i=0;i<observed.size();i++){
	rohMuWindow win;
	win.undef    = observed[i].undef || !(observed[i].weight>0);
	win.chrBreak = observed[i].chrBreak;
	win.weight   = win.undef ? 0.0 : double(observed[i].weight);
	win.count    = win.undef ? 0.0 : limit( floor( double(observed[i].h)*size ) , 0.0 , hMax*size );
	windows.push_back(win);
	if(!win.undef){
	    toReturn.definedWindows += 1.0;
	    if(win.count > mu0Max)
		countsAbove.push_back(win.count);
	}
    }

    if(toReturn.definedWindows == 0)
	return toReturn;

    if(mu0Max <= mu0Min){
	toReturn.status = ROHMUNOROOM;
	return toReturn;
    }

    double mu1Start = 1.0e-3*size;
    if(!countsAbove.empty()){
	sort(countsAbove.begin(),countsAbove.end());
	mu1Start = countsAbove[ countsAbove.size()/2 ];
    }
    mu1Start = limit(mu1Start,hMin*size,hMax*size);

    //starting points. The first is a genome with few or no ROHs and the default rate
    const int    numberOfStarts            = 5;
    const double mu0Starts    [numberOfStarts] = { mu0Min , mu0Min , 0.25*mu0Max , 0.5*mu0Max , mu0Max };
    const double pTransStarts [numberOfStarts] = { 1.0e-3 , 0.1    , 0.1         , 0.1        , 0.1    };
    bool         atUpperLimit = false;
    double         bestLogLike=-1.0*numeric_limits<double>::infinity();
    vector<double> pROH(windows.size(),0.0);

    for(int start=0;start<numberOfStarts;start++){
	rohMuParameters par;
	par.mu1    = mu1Start;
	par.mu0    = limit( mu0Starts[start] , mu0Min , max(mu0Min,min(mu0Max,ROHMUMAXFRACTION*par.mu1)) );
	par.s      = min(100.0,sMax);
	par.pTrans = pTransStarts[start];

	double logLike=-1.0*numeric_limits<double>::infinity();
	double switches,transitions;

	for(int iteration=0;iteration<EMMAXITERATIONS;iteration++){
	    const double logLikeNew = expectation(windows,par,priorCount,pROH,switches,transitions);
	    const bool   converged  = (logLikeNew-logLike) < EMTOLERANCE;
	    logLike = logLikeNew;
	    if(converged)
		break;

	    //for a given s, the most likely mean is the weighted average of the counts
	    double sum0=priorCount , total0=1.0;
	    double sum1=0.0        , total1=0.0;
	    for(size_t i=0;i<windows.size();i++){
		sum0   += windows[i].weight*     pROH[i] *windows[i].count;
		total0 += windows[i].weight*     pROH[i];
		sum1   += windows[i].weight*(1.0-pROH[i])*windows[i].count;
		total1 += windows[i].weight*(1.0-pROH[i]);
	    }
	    //The likelihood has a single peak for each mean, the closest value within the limits is
	    //the best. One mean at a time since the limit on mu0/mu1 involves both
	    double mu1Min = hMin*size;
	    if(par.mu0 > mu0Min)
		mu1Min = min( max( mu1Min , par.mu0/ROHMUMAXFRACTION ) , hMax*size );
	    if(total1 > 1.0e-6)
		par.mu1 = limit( sum1/total1 , mu1Min , hMax*size );
	    const double mu0MaxForMu1 = max( mu0Min , min(mu0Max,ROHMUMAXFRACTION*par.mu1) );
	    par.mu0       = limit( sum0/total0 , mu0Min , mu0MaxForMu1 );
	    if(transitions > 0)
		par.pTrans = limit( switches/transitions , PTRANSMIN , PTRANSMAX );
	    par.s   = maximizeS(windows,pROH,priorCount,par.mu0,par.mu1,par.s,sMax);
	}

	if(logLike > bestLogLike){
	    bestLogLike           = logLike;
	    toReturn.rohmuFit     = par.mu0/size;
	    toReturn.h            = par.mu1/size;
	    toReturn.s            = par.s;
	    toReturn.pTrans       = par.pTrans;
	    atUpperLimit          = par.mu0 >= (1.0-1.0e-6)*min(mu0Max,ROHMUMAXFRACTION*par.mu1);
	    toReturn.rohWindows   = 0.0;
	    for(size_t i=0;i<windows.size();i++)
		if(!windows[i].undef)
		    toReturn.rohWindows += pROH[i];
	}
    }

    if(toReturn.rohWindows < 1.0 || toReturn.rohmuFit <= rohmuDefault*(1.0+1.0e-6))
	return toReturn; //default

    if(toReturn.definedWindows-toReturn.rohWindows < 1.0){
	toReturn.status = ROHMUONESTATE;
    }else if(toReturn.s < SMINREACHED && toReturn.pTrans > PTRANSNOSEGMENT){
	toReturn.status = ROHMUNOTCONTIGUOUS;
    }else{
	toReturn.rohmu  = toReturn.rohmuFit;
	toReturn.status = atUpperLimit ? ROHMUATLIMIT : ROHMUINFERRED;
    }

    return toReturn;
}

string rohMuStatusToString(const rohMuStatus status){
    switch(status){
    case ROHMUINFERRED:
	return "(inferred from the data)";
    case ROHMUISDEFAULT:
	return "(default, there are no ROHs in the data that suggest a higher rate. If some are visible on the plots, try a higher --minss1M)";
    case ROHMUATLIMIT:
	return "(inferred from the data, WARNING: highest rate allowed, regions of low diversity could be mistaken for ROHs, please inspect the plots)";
    case ROHMUONESTATE:
	return "(default, WARNING: could not be inferred, all windows have a similar and low rate, cannot tell if they are all in ROHs or if the diversity is low)";
    case ROHMUNOTCONTIGUOUS:
	return "(default, WARNING: could not be inferred, the windows with a low rate do not form contiguous segments)";
    case ROHMUNOROOM:
	return "(default, WARNING: could not be inferred, --minss1M is too low)";
    }
    return "";
}
