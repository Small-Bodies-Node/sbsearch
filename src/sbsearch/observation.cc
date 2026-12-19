#include "sbsearch/config.h"

#include <algorithm>
#include <cinttypes>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <boost/json.hpp>
#include <s2/s2error.h>
#include <s2/s2polygon.h>
#include <s2/s2latlng.h>

#include "sbsearch/date.h"
#include "sbsearch/json.h"
#include "sbsearch/observation.h"
#include "sbsearch/exceptions.h"
#include "sbsearch/polygons.h"
#include "sbsearch/table.h"
#include "sbsearch/vertices.h"
#include "sbsearch/util/optional.h"

using namespace sbsearch::table;
using std::string;
using std::vector;

namespace sbsearch
{
    Observation::Observation(string_view source,
                             string_view observatory,
                             string_view product_id,
                             const double mjd_start,
                             const double mjd_stop,
                             string_view fov,
                             const Terms &terms,
                             const optional<int64_t> &observation_id,
                             const optional<string> &center,
                             const optional<string> &meta,
                             const double mjd_added)
        : source_(source),
          observatory_(observatory),
          product_id_(product_id),
          observation_id_(observation_id),
          mjd_start_(mjd_start),
          mjd_stop_(mjd_stop),
          fov_(fov),
          terms_(terms),
          center_(center),
          meta_(meta),
          mjd_added_(mjd_added)
    {
        is_valid();
    }

    bool Observation::is_valid() const
    {
        // checks `fov`: must be parsable into at least 3 vertices
        // ensures that stop >= start
        vector<S2Point> vertices = make_vertices(fov_);
        if (vertices.size() < 3)
            throw ObservationError("FOV must be parsable into at least three vertices");

        if (mjd_stop_ < mjd_start_)
            throw ObservationError("stop is before start");

        return true;
    }

    std::ostream &operator<<(std::ostream &os, const Observation &observation)
    {
        auto format_date = [&observation](double mjd)
        { return observation.format.date == Date::Format::MJD
                     ? std::to_string(mjd)
                     : Date(mjd).iso(); };

        os
            << observation.observation_id().value_or(-1) << "  "
            << '"' << observation.source() << '"'
            << "  "
            << '"' << observation.observatory() << '"'
            << "  "
            << '"' << observation.product_id() << '"'
            << "  "
            << format_date(observation.mjd_start()) << "  "
            << format_date(observation.mjd_stop()) << "  "
            << (observation.mjd_stop() - observation.mjd_start()) * 86400;

        if (observation.format.show_fov)
            os << "  "
               << '"' << observation.fov() << '"';

        if (observation.format.show_meta)
            os << "  "
               << '"' << observation.meta().value_or("") << '"';

        return os;
    }

    bool Observation::is_same_fov(const Observation &other) const
    {
        // if the strings are the same, we're done
        if (fov_ == other.fov_)
            return true;

        S2Polygon this_polygon, other_polygon;
        make_polygon(*this, this_polygon);
        make_polygon(other, other_polygon);
        return this_polygon.BoundaryEquals(other_polygon);
    }

    bool Observation::operator==(const Observation &other) const
    {
        return (
            (source_ == other.source_) &
            (observatory_ == other.observatory_) &
            (product_id_ == other.product_id_) &
            (observation_id_ == other.observation_id_) &
            (mjd_start_ == other.mjd_start_) &
            (mjd_stop_ == other.mjd_stop_) &
            is_same_fov(other) &
            (meta_ == other.meta_));
    }

    vector<string> Observations::source() const
    {
        return get_data_vector<vector<string>>(&Observation::source);
    }

    vector<string> Observations::observatory() const
    {
        return get_data_vector<vector<string>>(&Observation::observatory);
    }

    vector<string> Observations::product_id() const
    {
        return get_data_vector<vector<string>>(&Observation::product_id);
    }

    vector<optional<int64_t>> Observations::observation_id() const
    {
        return get_data_vector<vector<optional<int64_t>>>(&Observation::observation_id);
    }

    vector<double> Observations::mjd_start() const
    {
        return get_data_vector<vector<double>>(&Observation::mjd_start);
    }

    vector<double> Observations::mjd_stop() const
    {
        return get_data_vector<vector<double>>(&Observation::mjd_stop);
    }

    vector<string> Observations::fov() const
    {
        return get_data_vector<vector<string>>(&Observation::fov);
    }

    vector<optional<string>> Observations::center() const
    {
        return get_data_vector<vector<optional<string>>>(&Observation::center);
    }

    vector<Observation::Terms> Observations::terms() const
    {
        return get_data_vector<vector<Observation::Terms>>(&Observation::terms);
    }

    vector<optional<string>> Observations::meta() const
    {
        return get_data_vector<vector<optional<string>>>(&Observation::meta);
    }

    vector<double> Observations::mjd_added() const
    {
        return get_data_vector<vector<double>>(&Observation::mjd_added);
    }

    vector<double> Observations::mjd_mid() const
    {
        return get_data_vector<vector<double>>(&Observation::mjd_mid);
    }

    vector<double> Observations::exposure() const
    {
        return get_data_vector<vector<double>>(&Observation::exposure);
    }

    std::ostream &operator<<(std::ostream &os, const Observations &observations)
    {
        auto format_dates = [](vector<double> mjds)
        {
            vector<string> dates(mjds.size());
            std::transform(mjds.begin(), mjds.end(), dates.begin(),
                           [](const double mjd)
                           { return Date(mjd).iso(); });
            return dates;
        };

        int n = observations.size();

        Table table;
        table.add(Column("observation_id", "%" PRId64,
                         util::optionals_to_values(observations.observation_id(),
                                                   (int64_t)-1)));
        table.add(Column("source", "%s", observations.source()));
        table.add(Column("product_id", "%s", observations.product_id()));
        table.add(Column("observatory", "%s", observations.observatory()));

        if (observations.format.date == Date::Format::MJD)
        {
            table.add(Column("date_start", "%.6lf", observations.mjd_start()));
            table.add(Column("date_stop", "%.6lf", observations.mjd_stop()));
        }
        else
        {
            table.add(Column("date_start", "%s", format_dates(observations.mjd_start())));
            table.add(Column("date_stop", "%s", format_dates(observations.mjd_stop())));
        }

        table.add(Column("exposure", "%.3lf", observations.exposure()));
        if (observations.format.show_fov)
            table.add(Column("fov", "%s", observations.fov()));
        if (observations.format.show_meta)
            table.add(Column("meta", "%s",
                             util::optionals_to_values(observations.meta(), string(""))));

        os << table;
        return os;
    }

    void Observations::remove_duplicate_observation_ids()
    {
        std::unordered_set<int64_t> unique_ids;
        unique_ids.reserve(data.size());

        auto is_duplicate = [&](auto const &observation)
        { return !unique_ids.insert(observation.observation_id().value_or(-1)).second; };

        data.erase(std::remove_if(data.begin(), data.end(), is_duplicate), data.end());
    }
}

namespace boost::json
{
    void tag_invoke(const value_from_tag &, value &jv, const sbsearch::Observation &obs)
    {
        auto format_date = [&obs](double mjd)
        { return obs.format.date == sbsearch::Date::Format::MJD
                     ? value_from(mjd)
                     : value_from(sbsearch::Date(mjd).iso()); };

        jv = {
            {"source", obs.source()},
            {"observatory", obs.observatory()},
            {"product_id", obs.product_id()},
            {"observation_id", value_from(obs.observation_id())},
            {"date_start", format_date(obs.mjd_start())},
            {"date_stop", format_date(obs.mjd_stop())},
            {"fov", obs.fov()},
            {"center", value_from(obs.center())},
            {"terms", value_from(obs.terms())},
            {"meta", value_from(obs.meta())},
            {"date_added", format_date(obs.mjd_added())},
        };
    }

    sbsearch::Observation tag_invoke(const value_to_tag<sbsearch::Observation> &, const value &jv)
    {
        auto get_mjd = [&jv](string_view key)
        {
            if (const string *date = jv.at(key).if_string())
                return sbsearch::Date(*date).mjd();
            else
                return jv.at(key).get_double();
        };

        for (std::string_view key : {"source", "observatory", "product_id", "date_start", "date_stop", "fov"})
            if (!jv.as_object().contains(key))
                throw sbsearch::ParseError("observation object missing key " + std::string(key));

        try
        {
            sbsearch::Observation obs(
                jv.at("source").get_string(),
                jv.at("observatory").get_string(),
                jv.at("product_id").get_string(),
                get_mjd("date_start"),
                get_mjd("date_stop"),
                jv.at("fov").get_string());

            if (jv.at("terms").is_array())
                obs.terms(value_to<sbsearch::Observation::Terms>(jv.at("terms")));

            if (jv.at("observation_id").is_array())
                obs.observation_id(value_to<int64_t>(jv.at("observation_id")));

            std::string str;
            if (auto p = jv.at("center").if_string())
            {
                str = *p;
                obs.center(str);
            }

            if (auto p = jv.at("meta").if_string())
            {
                str = *p;
                obs.center(str);
            }

            obs.mjd_added(get_mjd("date_added"));

            return obs;
        }
        catch (std::exception)
        {
            throw sbsearch::ParseError("could not read observation from JSON value: " +
                                       serialize(jv));
        }
    }

    void tag_invoke(const value_from_tag &, value &jv, const sbsearch::Observations &observations)
    {
        jv.emplace_array();
        for (sbsearch::Observation obs : observations)
        {
            obs.format = observations.format;
            jv.as_array().emplace_back(value_from(obs));
        }
    }

    sbsearch::Observations tag_invoke(const value_to_tag<sbsearch::Observations> &, const value &jv)
    {
        if (!jv.if_array())
            throw sbsearch::ParseError("expected an array, got " +
                                       std::string(sbsearch::json::to_string(jv.kind())));

        sbsearch::Observations observations;
        int n = jv.as_array().size();
        observations.data.reserve(n);

        for (int i = 0; i < n; i++)
            observations.data.push_back(value_to<sbsearch::Observation>(jv.at(i)));

        return observations;
    }
}