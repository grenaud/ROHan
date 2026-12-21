/*
 * RohMuEstimator
 * Infers --rohmu, the rate of heterozygosity measured inside of ROHs, from the local
 * estimates of heterozygosity
 *
 * There should be no heterozygous sites in a ROH yet the measured rate is not zero due to
 * e.g. miscalibrated base qualities, mismappings and recent mutations. This background
 * rate is specific to a data set. It is a parameter of the HMM like any other, this finds
 * its most likely value along with the ones of the 3 remaining parameters (h outside of
 * ROHs, non-recombining segments per window, probability of transition) using the EM
 * algorithm. The model is the one used by runHMM().
 *
 * - The estimate is the average rate over the windows, each weighted by its posterior
 *   probability of being in a ROH.
 * - The prior is a single additional ROH window with the default value of --rohmu. It is
 *   outweighed by a few ROH windows. Without any ROH in the data, there is nothing to
 *   learn rohmu from and the default value is returned.
 * - EM finds local maxima, hence multiple starting points are used and the best is kept.
 *
 * Windows with a low diversity which are not in ROHs (ex: selective sweeps) look like ROHs
 * with a high background rate. To avoid mistaking one for the other:
 * - rohmu is at most rohmuMax and at most ROHMUMAXFRACTION of the rate outside of ROHs
 * - the default is used if the data cannot tell ROHs from the rest, see rohMuStatus
 * rohmu is never below the default: a lower value does not help to find ROHs but misses the
 * ones where a few heterozygous sites were measured.
 *
 */

#ifndef RohMuEstimator_h
#define RohMuEstimator_h

#include <string>
#include <vector>

#include "Hmm.h"

using namespace std;

//rohmu cannot exceed this fraction of the rate of heterozygosity outside of ROHs
#define ROHMUMAXFRACTION (1.0/5.0)

typedef enum {
    ROHMUINFERRED,         // inferred from the data
    ROHMUISDEFAULT,        // the data does not support anything above the default
    ROHMUATLIMIT,          // inferred but the upper limit was reached
    ROHMUONESTATE,         // default, (almost) all windows have the same low rate
    ROHMUNOTCONTIGUOUS,    // default, the windows with a low rate do not form segments
    ROHMUNOROOM            // default, the upper limit is below it
} rohMuStatus;

typedef struct {
    double rohmu;          // value to use for the HMM
    rohMuStatus status;    // where the value comes from
    double rohmuFit;       // most likely rate of heterozygosity in ROHs
    double h;              // same for the rate outside of ROHs
    double s;              // number of non-recombining segments per window
    double pTrans;         // probability of transition
    double rohWindows;     // expected number of windows in ROHs
    double definedWindows; // number of windows with an estimate of heterozygosity
} rohMuEstimate;

rohMuEstimate estimateRohMu(const vector<emissionUndef> & observed,
			    const unsigned int            sizeChunk,
			    const double                  rohmuDefault,
			    const double                  rohmuMax, //upper limit for rohmu
			    const double                  hMin,     //limits for h outside of ROHs
			    const double                  hMax);

//explanation for the user
string rohMuStatusToString(const rohMuStatus status);

#endif
