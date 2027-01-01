#include <iostream>
#include <string>
#include <vector>

#include "sbsearch/cli.h"
#include "sbsearch/config.h"
#include "sbsearch/constants.h"
#include "sbsearch/env.h"
#include "sbsearch/exceptions.h"
#include "sbsearch/indexer.h"
#include "sbsearch/logging.h"
#include "sbsearch/sbsearch.h"
#include "sbsearch/units.h"
#include "sbsearch/sbsdb/configuration.h"
#include "sbsearch/sbsdb/get.h"
#include "sbsearch/sbsdb/postgresql.h"
#include "sbs-configure/arguments.h"

using namespace sbsearch;
using namespace sbsearch::cli;
namespace u = sbsearch::units;
using std::cerr;
using std::cout;
using std::endl;
using std::string;
using std::vector;

namespace sbsearch::sbs_configure
{
    void print_indexer_options(const Indexer::Options &options)
    {
        cout << "  Maximum spatial cells: " << options.max_spatial_index_cells()
             << "\n  Minimum spatial level: " << options.min_spatial_level()
             << " (" << options.max_spatial_resolution() * u::convert(u::rad, u::deg) << " deg)"
             << "\n  Maximum spatial level: " << options.max_spatial_level()
             << " (" << options.min_spatial_resolution() * u::convert(u::rad, u::deg) << " deg)" << endl;
    }

    void print_partition_options(const sbsdb::Configuration::PartitionOptions &options)
    {
        int span = options.mjd_stop - options.mjd_start;
        int n_partitions = span / options.size + static_cast<int>(span % options.size > 0);

        cout << "  Start date: " << options.mjd_start
             << " (" << Date(options.mjd_start).iso().substr(0, 10) << ")"
             << "\n  Stop date: " << options.mjd_stop
             << " (" << Date(options.mjd_stop).iso().substr(0, 10) << ")"
             << "\n  Size: " << options.size << " days (" << n_partitions << " partitions)" << endl;
    }

    template <typename DB>
    void sbs_configure(int argc, char **argv)
    {
        Arguments args = get_arguments(argc, argv);

        SBSearch<DB> sbs(args.database, {args.log_file,
                                         args.log_level(),
                                         false,
                                         args.threads});
        Logger::info() << "SBSearch database configuration tool." << std::endl;

        if (args.drop_indices)
        {
            cout << "Dropping observations indices." << endl;
            sbs.drop_observations_indices();
            return;
        }

        auto exists = sbs.db()->tables_exist();
        bool unconfigured = !exists["configuration"];

        sbsdb::Configuration current_config;
        if (unconfigured && !args.create)
            cout << "Database is unconfigured.  Re-run with --create when ready." << endl;
        else if (!unconfigured)
            current_config = sbsdb::get::configuration(sbs.db());

        // now get the user's arguments, using the previous configuration (if
        // any) as the default
        args = get_arguments(argc, argv, current_config);

        if (unconfigured && !args.create)
        {
            cout << "\nRequested configuration:\n";
            print_indexer_options(args.config.indexer);
            print_partition_options(args.config.partition);
            cout << "\n";
            return;
        }

        cout << "\nCurrent configuration:\n";
        print_indexer_options(current_config.indexer);
        print_partition_options(current_config.partition);
        cout << "\n";

        if (!(args.reindex || args.repartition || args.create))
            return;

        cout << "\nNew configuration:\n";
        if (args.reindex || args.create)
            print_indexer_options(args.config.indexer);

        if (args.repartition || args.create)
        {
            print_partition_options(args.config.partition);
            cout << "\n";
            if (!args.create)
                throw SBSException("Repartitioning is not yet implemented.");
        }

        cout << "\n";
        if (!cli::confirm("Continue?"))
            return;

        if (args.create)
            sbs.db()->setup_tables(args.config);

        if (args.reindex || args.create)
            sbs.reindex_database_terms(args.config.indexer);
    }
}

int main(int argc, char **argv)
{
    try
    {
        // get basic CLI stuff first to tell us which flavor of database to use
        string database = sbs_configure::get_arguments(argc, argv).database;
        if (database.substr(0, 8) == "postgres")
            sbs_configure::sbs_configure<sbsdb::Postgresql>(argc, argv);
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