/*

Adds ZTF observations from a ZChecker v2 sqlite3 database.

sqlite> select * from ztf inner join obs using (obsid) limit 10;
0     1   2       3       4        5     6     7   8    9   10         11    12          13     14      15       16       17     18       19      20
obsid|pid|nightid|obsdate|infobits|field|ccdid|qid|rcid|fid|filtercode|expid|filefracday|seeing|airmass|moonillf|maglimit|source|jd_start|jd_stop|fov
1|287354235215|1|2017-10-15 08:30:20|1171712|656|14|1|52|2|zr|28735423|20171015354109|0.939925015|1.09000003|-0.205072999||ztf|2458041.8542361|2458041.85458332|AbT&?O'{}?M?g@?%?uY<Q=?1? ^T?CL?c'{?


*/

#include <iostream>
#include <optional>
#include <string>
#include <string_view>
#include <vector>
#include <sqlite3.h>
#include <boost/json.hpp>

#include <sbsearch/csv.h>
#include <sbsearch/date.h>
#include <sbsearch/logging.h>
#include <sbsearch/observation.h>
#include <sbsearch/progress_widgets.h>
#include <sbsearch/sbsearch.h>
#include <sbsearch/sbsdb/postgresql.h>
#include <sbsearch/util/string.h>

#define TESTING false
#define RAD (180 / M_PI)

using namespace sbsearch;
using sbsearch::util::join;
using sbsearch::util::string_view_to_optional_double;
using std::cerr;
using std::cout;
using std::string;
namespace bjson = boost::json;

string get_fov(sqlite3_stmt *statement)
{
    // fov contains 10 doubles = 5 ra, dec pairs; the first is the center, the
    // remainder are the corners
    std::vector<double> coords(10);
    const void *blob = sqlite3_column_blob(statement, 20);
    int byte_count = sqlite3_column_bytes(statement, 20);

    if (!(blob && byte_count > 0))
        throw "Malformed fov blob";

    const size_t n = static_cast<size_t>(byte_count) / sizeof(double);
    if (n != 10)
        throw "Bad fov length";
    std::memcpy(coords.data(), blob, byte_count);

    vector<string> corners;
    corners.push_back(join(vector<double>{coords[2] * RAD, coords[3] * RAD}, ":"));
    corners.push_back(join(vector<double>{coords[4] * RAD, coords[5] * RAD}, ":"));
    corners.push_back(join(vector<double>{coords[6] * RAD, coords[7] * RAD}, ":"));
    corners.push_back(join(vector<double>{coords[8] * RAD, coords[9] * RAD}, ":"));
    return join(corners, ",");
}

std::optional<double> sqlite3_column_optional_double(sqlite3_stmt *statement, int col)
{
    std::optional<double> value;
    if (sqlite3_column_type(statement, col) != SQLITE_NULL)
        value = sqlite3_column_double(statement, col);
    return value;
}

std::string_view sqlite3_column_string_view(sqlite3_stmt *statement, int col)
{
    const unsigned char *text = sqlite3_column_text(statement, col);
    int n = sqlite3_column_bytes(statement, col);

    std::string_view sv;
    if (text != nullptr)
        sv = std::string_view(reinterpret_cast<const char *>(text), n);
    else
        sv = std::string_view{};
    return sv;
}

template <typename DB>
void add(SBSearch<DB> &sbs, sqlite3 *zdb)
{
    string line;
    ProgressTriangle progress;

    sbs.drop_observations_indices();

    Observations observations;
    const int batch_size = 10'000;
    observations.data.reserve(batch_size);

    const char *cmd = "SELECT * FROM ztf INNER JOIN obs USING (obsid);";
    sqlite3_stmt *statement;

    if (sqlite3_prepare_v2(zdb, cmd, -1, &statement, nullptr) != SQLITE_OK)
        throw "Cannot execute select statement";

    int status;
    while (true)
    {
        int count = 0;
        observations.data.clear();
        while ((status = sqlite3_step(statement)) == SQLITE_ROW && count < batch_size)
        {
            Observation obs;
            obs.source("ztf");
            obs.observatory("I41");

            obs.product_id(sqlite3_column_string_view(statement, 1));
            obs.mjd_start(sqlite3_column_double(statement, 18) - 2400000.5);
            obs.mjd_stop(sqlite3_column_double(statement, 19) - 2400000.5);
            obs.fov(get_fov(statement));

            bjson::value jv;
            jv = {
                {"nightid", sqlite3_column_int(statement, 2)},
                {"infobits", sqlite3_column_int(statement, 4)},
                {"field", sqlite3_column_int(statement, 5)},
                {"ccdid", sqlite3_column_int(statement, 6)},
                {"qid", sqlite3_column_int(statement, 7)},
                {"rcid", sqlite3_column_int(statement, 8)},
                {"filtercode", sqlite3_column_string_view(statement, 10)},
                {"expid", sqlite3_column_int(statement, 11)},
                {"filefracday", sqlite3_column_int64(statement, 12)},
                {"seeing", bjson::value_from(sqlite3_column_optional_double(statement, 13))},
                {"airmass", sqlite3_column_double(statement, 14)},
                {"moonillf", sqlite3_column_double(statement, 15)},
                {"maglimit", bjson::value_from(sqlite3_column_optional_double(statement, 16))},
            };
            obs.meta(bjson::serialize(jv));

            observations.append(obs);
            count++;
        }

        if (!TESTING)
            sbs.add_observations(observations);

        progress.update(observations.size());

        if (status != SQLITE_ROW)
            break;
    }
    sqlite3_finalize(statement);

    if (TESTING)
        Logger::info() << "Processed " << progress.count() << " observations." << std::endl;
    else
        Logger::info() << "Added " << progress.count() << " observations." << std::endl;

    sbs.create_observations_indices();
}

int main(int argc, char *argv[])
{
    try
    {
        SBSearch<sbsdb::Postgresql> sbs("postgresql:///zchecker",
                                        {"sbsearch.log", LogLevel::INFO, false, 16});
        Logger::info() << argv[0] << std::endl;

        sqlite3 *zdb;
        if (sqlite3_open("zchecker.db", &zdb) != SQLITE_OK)
        {
            Logger::error() << "Cannot open database: " << sqlite3_errmsg(zdb) << '\n';
            throw sqlite3_errmsg(zdb);
        }

        Logger::info() << "Reading observations from zchecker database." << std::endl;
        add(sbs, zdb);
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
}
