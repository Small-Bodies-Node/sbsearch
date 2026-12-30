#ifndef SBS_SBSCONFIGURE_ARGUMENTS_H_
#define SBS_SBSCONFIGURE_ARGUMENTS_H_

#include "sbsearch/config.h"
#include "sbsearch/cli.h"
#include "sbsearch/sbsdb/configuration.h"

using namespace sbsearch;
using namespace sbsearch::cli;

namespace sbsearch::sbs_configure
{
    struct Arguments : CommonArguments
    {
        bool create = false;
        sbsdb::Configuration config;
        bool drop_indices = false;
        bool reindex = false;
        bool repartition = false;
        unsigned int threads = 2;
    };

    Arguments get_arguments(int argc,
                            char *argv[],
                            sbsdb::Configuration default_config = sbsdb::Configuration());
}

#endif