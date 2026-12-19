#ifndef SBS_SBSOBSERVATORY_ARGUMENTS_H_
#define SBS_SBSOBSERVATORY_ARGUMENTS_H_

#include <string>

#include "sbsearch/cli.h"
#include "sbsearch/config.h"
#include "sbsearch/observatory.h"

using namespace sbsearch;
using namespace sbsearch::cli;

using std::string;

namespace sbsearch::sbs_observatory
{
    struct Arguments : CommonArguments
    {
        string action;
        Observatory observatory;
        string output_filename;
    };

    Arguments get_arguments(int argc, char *argv[]);
}

#endif