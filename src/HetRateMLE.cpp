/*
 * HetRateMLE
 * see HetRateMLE.h for the model
 *
 */

#include "HetRateMLE.h"

#include <cmath>
#include <limits>

//stop when the next step would be smaller than this fraction of the standard error of h
#define HETRATETOLERANCE     1.0e-6
#define HETRATEMAXITERATIONS 200

//first value of h that is evaluated, the result does not depend on it
#define HETRATESTART         1.0e-3

//A and B of a site which has no information about h (ex: reads with a mapping quality of 0) are
//equal but for rounding errors, relative differences below this are considered to be such errors
#define HETRATEROUNDING      1.0e-14

//95% quantile of a chi-square with one degree of freedom
#define CHISQ95              3.84

void HetRateMLE::reserve(const unsigned int numberOfSites){
    a.reserve(numberOfSites);
    d.reserve(numberOfSites);
    w.reserve(numberOfSites);
}

void HetRateMLE::addSite(const long double likHom,const long double likHet,const double weight){
    const long double sum = likHom+likHet;

    if( !(sum>0) || !(weight>0) ) //impossible under every genotype or a coverage that is ignored
	return;

    const double d_ = double( (likHet-likHom)/sum );
    if(fabs(d_) < HETRATEROUNDING) //does not depend on h, also the case if there are no usable bases
	return;

    a.push_back( double(likHom/sum) );
    d.push_back( d_ );
    w.push_back( weight );
}

double HetRateMLE::derivatives(const double h,double & secondDerivative) const{
    double sumD1=0.0;
    double sumD2=0.0;
    const size_t n = a.size();

    for(size_t i=0;i<n;i++){
	const double g = d[i]/(a[i]+h*d[i]);
	sumD1 += w[i]*g;
	sumD2 += w[i]*g*g;
    }

    secondDerivative = -1.0*sumD2;
    return sumD1;
}

double HetRateMLE::dropFromZero(const double h) const{
    double drop=0.0;
    const size_t n = a.size();

    for(size_t i=0;i<n;i++)
	drop -= w[i]*log1p( h*d[i]/a[i] );

    return drop;
}

hetRateEstimate HetRateMLE::estimate(const double hUpper) const{
    hetRateEstimate toReturn;
    toReturn.h            = 0.0;
    toReturn.errb         = 0.0;
    toReturn.dldh0        = 0.0;
    toReturn.atZero       = false;
    toReturn.hasConverged = false;
    toReturn.iterations   = 0;

    if(a.empty()) //the likelihood is flat
	return toReturn;

    double d2;
    toReturn.dldh0 = derivatives(0.0,d2);
    toReturn.iterations++;

    if(toReturn.dldh0 <= 0){
	//The likelihood is the highest at h=0. The second derivative says nothing about the
	//uncertainty there, use the h for which the likelihood ratio test rejects:
	//       2*( l(0) - l(h) ) = 3.84
	//The function is convex and increasing in h and lies above its tangent at zero: the
	//starting point is above the solution and Newton's method goes down to it monotonically
	toReturn.atZero = true;

	double h_ = hUpper;
	if( -1.0*toReturn.dldh0*hUpper > CHISQ95/2.0 )
	    h_    = CHISQ95/(-2.0*toReturn.dldh0);

	for(int i=0;i<HETRATEMAXITERATIONS;i++){
	    const double excess = dropFromZero(h_) - CHISQ95/2.0;
	    const double slope  = -1.0*derivatives(h_,d2);
	    toReturn.iterations++;

	    if(excess <= 0 || slope <= 0)
		break;
	    const double step = excess/slope;
	    h_ -= step;
	    if(step < HETRATETOLERANCE*h_)
		break;
	}

	toReturn.errb         = h_;
	toReturn.hasConverged = true;
	return toReturn;
    }

    //The maximum is inside (0,hUpper) if the first derivative is negative at hUpper
    double hLeft  = 0.0;    //l'(h) > 0
    double hRight = hUpper; //l'(h) < 0

    if(derivatives(hUpper,d2) >= 0){
	toReturn.iterations++;
	toReturn.h    = hUpper;
	toReturn.errb = 1.96/sqrt(-1.0*d2);
	return toReturn;//the rate is at least hUpper, did not converge
    }
    toReturn.iterations++;

    double h = HETRATESTART < hUpper ? HETRATESTART : hUpper/2.0;

    for(int i=0;i<HETRATEMAXITERATIONS;i++){
	const double d1 = derivatives(h,d2);
	toReturn.iterations++;

	if(d1 > 0)
	    hLeft  = h;
	else
	    hRight = h;

	//Newton's method on 1/h instead of h. With n heterozygous sites out of m, the first
	//derivative is close to n/h - m which is linear in 1/h: this step would be exact.
	const double denominator = 1.0 + d1/(h*d2);
	double       hNew        = h/denominator;

	if( !(denominator>0) || !(hNew>hLeft) || !(hNew<hRight) ){
	    //outside of the bracket, divide it in half instead. On a log scale if it spans
	    //multiple orders of magnitude, small rates would take many iterations otherwise
	    if(hLeft > 0)
		hNew = sqrt(hLeft*hRight);
	    else
		hNew = hRight/10.0;
	}

	const double step = fabs(hNew-h);
	h = hNew;

	if( step*sqrt(-1.0*d2)                      < HETRATETOLERANCE ||
	    step/h < 4.0*numeric_limits<double>::epsilon() ){
	    toReturn.hasConverged = true;
	    break;
	}
    }

    derivatives(h,d2);
    toReturn.iterations++;

    toReturn.h    = h;
    toReturn.errb = 1.96/sqrt(-1.0*d2);
    return toReturn;
}
