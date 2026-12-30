// Show S2 cells for a given index
#include "sbsearch/config.h"

#include <iostream>
#include <string>
#include <vector>
#include <boost/json.hpp>
#include <s2/s2cell_id.h>
#include <s2/s2cell.h>
#include <s2/s2latlng.h>
#include <s2/s2polygon.h>
#include <s2/s2point.h>

// #include "sbsearch/constants.h"
// #include "sbsearch/env.h"
// #include "sbsearch/exceptions.h"
// #include "sbsearch/indexer.h"
// #include "sbsearch/logging.h"
// #include "sbsearch/sbsearch.h"
// #include "sbsearch/sbsdb/postgresql.h"
// #include "sbsearch/cli.h"

using std::cerr;
using std::cout;
using std::endl;
using std::string;
using std::vector;

struct Arguments : CommonArguments
{
    int level;
    string filename;
};

Arguments get_arguments(int argc, char *argv[])
{
    using namespace boost::program_options;

    Arguments args;

    positional_options_description positional;
    positional.add("level", 1);
    positional.add("filename", 2);

    options_description hidden("Hidden options");
    hidden.add_options()("level", value<int>(&args.level), "level");
    hidden.add_options()("filename", value<string>(&args.filename), "filename");

    options_description general("General options");
    general.add_options()(
        "help,h", "display this help and exit");

    options_description all("");
    all.add(general).add(hidden);

    variables_map vm;
    boost::program_options::store(command_line_parser(argc, argv).options(all).positional(positional).run(), vm);
    boost::program_options::notify(vm);

    if ((vm.count("help")) || !vm.count("level") || !vm.count("filename"))
    {
        cout << "Usage: show-cells level filename\n\n"
             << "Save S2 cell centers for a given level and polygons to a file.\n\n"
             << all << "\n";
        exit(0);
    }

    return args;
}
