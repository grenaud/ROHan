/*
 * HetRateMLE
 * Maximum likelihood estimate of the rate of heterozygosity h of one genomic window
 *
 * For a single site, the likelihood marginalized over the 16 ordered pairs of
 * (ancestral,derived) bases is
 *
 *    L(h) = \sum_{ba,bd} P(reads|ba,bd) P(ba,bd|h)
 *
 * where the prior P(ba,bd|h) is c*(1-h) if ba==bd and c*h otherwise, the constant c
 * depends on the base composition and on the ts/tv ratio but not on h. Therefore:
 *
 *    L(h) = (1-h) * A + h * B        A = \sum_{ba==bd} c P(reads|ba,bd)
 *                                    B = \sum_{ba!=bd} c P(reads|ba,bd)
 *
 * This is exact, not an approximation: A and B are all that is needed from a site and
 * they are computed once. With w the weight of the site (probability of its coverage):
 *
 *    log-likelihood     l(h)   =  \sum w * log(a + h*d)          a=A/(A+B) d=(B-A)/(A+B)
 *    first derivative   l'(h)  =  \sum w * d/(a + h*d)
 *    second derivative  l''(h) = -\sum w * [ d/(a + h*d) ]^2
 *
 * l''(h)<=0 everywhere so l is concave and has a single maximum, which a Newton method
 * kept inside of a bracket finds in a handful of iterations from any starting point.
 *
 */

#ifndef HetRateMLE_h
#define HetRateMLE_h

#include <vector>

using namespace std;

typedef struct {
    double h;             // maximum likelihood estimate
    double errb;          // half width of the 95% confidence interval
    double dldh0;         // first derivative at h=0
    bool   atZero;        // the likelihood decreases from h=0 onwards, the MLE is h=0
    bool   hasConverged;  // false if there is no information about h or if h is at the upper limit
    int    iterations;    // number of times the likelihood was evaluated
} hetRateEstimate;

class HetRateMLE{
private:
    vector<double> a;
    vector<double> d;
    vector<double> w;

public:
    void reserve(const unsigned int numberOfSites);

    //likHom and likHet are A and B above
    void addSite(const long double likHom,const long double likHet,const double weight);

    //first derivative (returned) and second derivative at h
    double derivatives(const double h,double & secondDerivative) const;

    //l(0) - l(h), only meaningful if the likelihood is not zero at h=0
    double dropFromZero(const double h) const;

    //maximizes the likelihood for h in [0,hUpper]
    hetRateEstimate estimate(const double hUpper) const;
};

#endif
