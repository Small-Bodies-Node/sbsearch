#ifndef SBS_SBSEPHEMERIS_ARGUMENTS_H_
#define SBS_SBSEPHEMERIS_ARGUMENTS_H_

#include <optional>
#include <string>
#include <vector>

#include "sbsearch/config.h"
#include "sbsearch/date.h"
#include "sbsearch/cli.h"

using namespace sbsearch::cli;
using std::optional;
using std::string;
using std::vector;

namespace sbsearch::sbs_ephemeris
{
    struct Arguments : CommonArguments
    {
        string action;

        string file;
        bool input_file;

        double max_age = 0;

        string target;
        bool major_body;
        string observer;
        optional<Date> start_date, stop_date;
        string step_size;

        double interpolate = -1;
        string output_filename;
        OutputFormat output_format = TABLE;
        Date::Format date_format = Date::Format::MJD;

        bool remove_all;
        bool cache = true;
    };

    Arguments get_arguments(int argc, char *argv[]);
}

#endif