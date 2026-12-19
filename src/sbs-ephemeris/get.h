#ifndef SBS_SBSEPHEMERIS_GET_H_
#define SBS_SBSEPHEMERIS_GET_H_

#include <string>

#include "sbsearch/config.h"
#include "sbsearch/date.h"
#include "sbsearch/ephemeris/ephemeris.h"
#include "sbsearch/moving_target.h"
#include "sbsearch/sbsearch.h"
#include "sbs-ephemeris/arguments.h"

using namespace sbsearch;

using sbsearch::ephemeris::Ephemeris;
using std::string;

namespace sbsearch::sbs_ephemeris
{
    // cli controller for sbs-ephemeris get action
    template <typename DB>
    void get(const Arguments &args, SBSearch<DB> &sbs);

    // Ephemeris segment length test for step_size = "auto".
    bool too_long(const Ephemeris::Point &a, const Ephemeris::Point &b);

    // get ephemeris data from horizons
    Ephemeris::Data get_from_horizons(const MovingTarget &target,
                                      string_view observer,
                                      const Date &start_date,
                                      const Date &stop_date,
                                      string_view step_size,
                                      const bool cache,
                                      const int recursion_step = 0,
                                      const bool refine = false);

    // Refine ephemeris data, replacing large steps with smaller steps.  Large
    // steps are identified with `too_long`.
    Ephemeris::Data refine_ephemeris(const MovingTarget &target,
                                     string_view observer,
                                     const Ephemeris::Data &data,
                                     const bool cache,
                                     const int recursion_step);
}

#endif