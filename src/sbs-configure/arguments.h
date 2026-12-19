#ifndef SBS_SBSCONFIGURE_ARGUMENTS_H_
#define SBS_SBSCONFIGURE_ARGUMENTS_H_

#include "sbsearch/config.h"
#include "sbsearch/indexer.h"
#include "sbsearch/cli.h"

using namespace sbsearch;
using namespace sbsearch::cli;

namespace sbsearch::sbs_configure
{
    struct Arguments : CommonArguments
    {
        bool create;
        Indexer::Options indexer_options;
        bool reconfigured;
        bool drop_indices;
        bool reindex;
        unsigned int threads;
    };

    Arguments get_arguments(int argc,
                            char *argv[],
                            Indexer::Options current_options = Indexer::Options());
}

#endif