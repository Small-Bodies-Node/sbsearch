#ifndef SBS_SBSOBSERVATION_SUMMARY_H_
#define SBS_SBSOBSERVATION_SUMMARY_H_

#include "sbs-observations/arguments.h"
#include "sbsearch/sbsearch.h"

namespace sbsearch::sbs_observations
{
    // Summarize observation coverage over the date range
    template <typename DB>
    void summarize(const Arguments &args, SBSearch<DB> &sbs);
}

#endif