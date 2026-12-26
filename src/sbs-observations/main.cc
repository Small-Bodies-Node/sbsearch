#include <iostream>
#include <map>
#include <string>
#include <vector>
#include <boost/json.hpp>
#include <boost/system.hpp>

#include "sbsearch/exceptions.h"
#include "sbsearch/logging.h"
#include "sbsearch/sbsearch.h"
#include "sbsearch/sbsdb/postgresql.h"
#include "sbs-observations/add.h"
#include "sbs-observations/arguments.h"
#include "sbs-observations/summarize.h"

using namespace sbsearch;
using namespace sbsearch::sbs_observations;
using sbsearch::sbsdb::Postgresql;
using std::cerr;
using std::cout;
using std::endl;
using std::string;
using std::vector;

namespace sbsearch::sbs_observations
{
    template <typename DB>
    void sbs_observations(int argc, char *argv[])
    {
        Arguments args = get_arguments(argc, argv);

        // Set log level
        int log_level = INFO;
        if (args.verbose)
            log_level = DEBUG;

        SBSearch<DB> sbs(args.database, {args.log_file, log_level, false, args.threads});
        Logger::info() << "SBSearch observation management tool." << endl;

        // Set log level
        if (args.verbose)
            Logger::get_logger().log_level(sbsearch::DEBUG);
        else
            Logger::get_logger().log_level(sbsearch::INFO);

        if ((args.action == "add") || (args.action == "update"))
            add(args, sbs);
        else if (args.action == "summarize")
            summarize<Postgresql>(args, sbs);
    }
}

int main(int argc, char *argv[])
{
    try
    {
        // get basic CLI stuff first to tell us which flavor of database to use
        string database = get_arguments(argc, argv).database;
        if (database.substr(0, 8) == "postgres")
            sbs_observations::sbs_observations<sbsdb::Postgresql>(argc, argv);
        else
            throw CliError("cannot determine database type from string " + database);
    }
    catch (std::exception &e)
    {
        cerr << "\nError: " << e.what() << "\n";
        return 1;
    }
    catch (const char *msg)
    {
        cerr << "\nError: " << msg << "\n";
        return 1;
    }
    return 0;
}
