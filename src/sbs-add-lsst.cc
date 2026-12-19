/*

Adds LSST Data Preview 2 images to an sbsearch database.

The input is a CSV formatted table from the Rubin Science Platform.  Query the
dp2.VisitDetector table, and get all rows (about 5,000,000).  Expected column
names:

SELECT band,zenithDistance,expTime,visitId,detector,seeing,obsStartMJD,
       llcra,llcdec,ulcra,ulcdec,urcra,urcdec,lrcra,lrcdec,magLim
FROM dp2.VisitDetector

band - Name of the band used to take the visit where this source was measured.
Abstract filter that is not associated with a particular instrument.

zenithDistance - deg - Zenith distance at observation mid-point.

expTime - s - Spatially-averaged duration of visit, accurate to 10ms.

visitId - Reference to the corresponding entry in the Visit table.

detector - Detector ID. A detector associated with a particular instrument (not
an observation of that detector).

seeing - arcsec - Mean measured FWHM of the PSF.

obsStartMJD - Start of the exposure in MJD, TAI, accurate to 10ms.

llcra... - deg - Right Ascension of upper left corner...

magLim - mag - 5-sigma limiting magnitude

*/

#include <iostream>
#include <string>
#include <boost/json.hpp>

#include "sbsearch/csv.h"
#include "sbsearch/logging.h"
#include "sbsearch/observation.h"
#include "sbsearch/progress_widgets.h"
#include "sbsearch/sbsearch.h"
#include "sbsearch/sbsdb/postgresql.h"
#include "sofa/sofa.h"
#include "sbsearch/util/string.h"

#define TESTING false

using namespace sbsearch;
using sbsearch::util::string_view_to_optional_double;
using std::cerr;
using std::cout;
using std::string;

class LSSTObservation : public Observation
{
public:
    friend CsvStream &operator>>(CsvStream &csv, LSSTObservation &observation)
    {
        namespace json = boost::json;
        observation = LSSTObservation();
        auto columns = csv.columns();

        // nothing to do
        if (!csv.good())
            return csv;

        vector<string> cells;
        csv >> cells;

        // skip lines without data
        if ((cells.size() == 0) || (cells[columns["llcra"]].size() == 0))
            return csv >> observation;

        try
        {
            observation.source("lsst dp2");
            observation.observatory("X05");
            observation.product_id(cells[columns["visitId"]] + "-" + cells[columns["detector"]]);

            // convert TAI to UTC
            double mjd_start_tai = std::stod(cells[columns["obsStartMJD"]]);
            double mjd_start, utc0;
            iauTaiutc(2400000.5, mjd_start_tai, &utc0, &mjd_start);

            observation.mjd_start(mjd_start);

            double exptime = std::stod(cells[columns["expTime"]]);
            observation.mjd_stop(mjd_start + exptime / 86400.);

            std::stringstream fov;
            fov << cells[columns["llcra"]] << ":" << cells[columns["llcdec"]] << ","
                << cells[columns["lrcra"]] << ":" << cells[columns["lrcdec"]] << ","
                << cells[columns["urcra"]] << ":" << cells[columns["urcdec"]] << ","
                << cells[columns["ulcra"]] << ":" << cells[columns["ulcdec"]];
            observation.fov(fov.str());

            observation.observation_id({});

            json::value jv;
            jv = {
                {"band", cells[columns["band"]]},
                {"zenithDistance", cells[columns["zenithDistance"]]},
                {"detector", cells[columns["detector"]]},
                {"seeing", json::value_from(string_view_to_optional_double(cells[columns["seeing"]]))},
                {"magLim", json::value_from(string_view_to_optional_double(cells[columns["magLim"]]))},
            };
            observation.meta(json::serialize(jv));
        }
        catch (std::invalid_argument &exc)
        {
            throw CsvError("invalid Observation data on line " + std::to_string(csv.line()) + ": " + exc.what());
        }

        return csv;
    }
};

template <typename DB>
void add(SBSearch<DB> &sbs, std::istream &input)
{
    string line;
    ProgressTriangle progress;

    sbs.drop_observations_indices();

    Observations observations;
    const int batch_size = 10'000;
    observations.data.reserve(batch_size);

    CsvStream csv(input);

    // peek first to set eof as needed
    while (csv.peek() && csv.good())
    {
        observations.data.clear();

        int count = 0;
        while (csv.peek() && csv.good() && count < batch_size)
        {
            LSSTObservation obs;
            csv >> obs;
            observations.data.push_back(std::move(obs));
            count++;
        }

        if (!TESTING)
        {
            sbs.add_observations(observations);
        }

        progress.update(observations.size());
    }

    if (TESTING)
        Logger::info() << "Processed " << progress.count() << " observations." << std::endl;
    else
        Logger::info() << "Added " << progress.count() << " observations." << std::endl;

    sbs.create_observations_indices();
}

int main(int argc, char *argv[])
{
    string filename;
    if (argc > 1)
        filename = string(argv[1]);
    else
    {
        cerr << "Usage: sbs-add-lsst <filename>" << std::endl;
        return 1;
    }

    try
    {
        SBSearch<sbsdb::Postgresql> sbs("postgres:///lsst-dp2",
                                        {"lsst.log", LogLevel::INFO, false, 16});
        Logger::info() << "sbs-add-lsst" << std::endl;

        Logger::info() << "Reading observations from " << filename << std::endl;
        std::ifstream input(filename);
        if (!input)
            throw FileError("error opening file: " + filename);
        add(sbs, input);
    }
    catch (std::exception &e)
    {
        cerr << "\nError: " << e.what() << "\n";
        return 1;
    }
}
