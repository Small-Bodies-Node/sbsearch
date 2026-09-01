#include <initializer_list>
#include <string>
#include <string_view>
#include <boost/json.hpp>

#include "config.h"
#include "exceptions.h"
#include "json.h"
#include "found.h"
#include "moving_target.h"
#include "observation.h"
#include "orbital_elements.h"
#include "query_info.h"
#include "ephemeris/ephemeris.h"
#include "ephemeris/interpolate.h"

using namespace sbsearch;
using sbsearch::ephemeris::Ephemeris;
using std::string;
using std::string_view;

namespace boost::json
{
    void tag_invoke(const value_from_tag &, value &jv, const Observation &obs)
    {
        auto format_date = [&obs](double mjd)
        { return obs.format.date == Date::Format::MJD
                     ? value_from(mjd)
                     : value_from(Date(mjd).iso()); };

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

    Observation tag_invoke(const value_to_tag<Observation> &, const value &jv)
    {
        auto get_mjd = [&jv](string_view key)
        {
            if (const string *date = jv.at(key).if_string())
                return Date(*date).mjd();
            else
                return jv.at(key).get_double();
        };

        for (std::string_view key : {"source", "observatory", "product_id", "date_start", "date_stop", "fov"})
            if (!jv.as_object().contains(key))
                throw ParseError("observation object missing key " + std::string(key));

        try
        {
            Observation obs(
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
            throw ParseError("could not read observation from JSON value: " +
                             serialize(jv));
        }
    }

    void tag_invoke(const value_from_tag &, value &jv, const Observations &observations)
    {
        jv.emplace_array();
        for (sbsearch::Observation obs : observations)
        {
            obs.format = observations.format;
            jv.as_array().emplace_back(value_from(obs));
        }
    }

    Observations tag_invoke(const value_to_tag<Observations> &, const value &jv)
    {
        if (!jv.if_array())
            throw ParseError("expected an array, got " +
                             std::string(sbsearch::json::to_string(jv.kind())));

        Observations observations;
        int n = jv.as_array().size();
        observations.data.reserve(n);

        for (int i = 0; i < n; i++)
            observations.data.push_back(value_to<Observation>(jv.at(i)));

        return observations;
    }

    void tag_invoke(const value_from_tag &, value &jv, const OrbitalElements &orbit)
    {
        auto to_optional_string_value = [](optional<long double> x)
        {
            return value_from(x.has_value()
                                  ? std::make_optional(std::to_string(*x))
                                  : std::nullopt);
        };

        jv = {
            {"description", "Heliocentric ecliptic elements in J2000 reference frame, IAU76/80 obliquity.  Angles in degrees, distances in au, rates as per day, dates in TDB."},
            {"epoch", std::to_string(orbit.epoch)},
            {"ec", std::to_string(orbit.ec)},
            {"qr", to_optional_string_value(orbit.qr)},
            {"Tp", to_optional_string_value(orbit.Tp)},
            {"om", std::to_string(orbit.om)},
            {"w", std::to_string(orbit.w)},
            {"in", std::to_string(orbit.in)},
            {"ma", to_optional_string_value(orbit.ma)},
            {"a", to_optional_string_value(orbit.a)},
            {"n", to_optional_string_value(orbit.n)},
        };
    }

    OrbitalElements tag_invoke(const value_to_tag<OrbitalElements> &, const value &jv)
    {
        using sbsearch::json::get_string_as_long_double;
        using sbsearch::json::get_string_as_optional_long_double;

        object obj = jv.as_object();
        return {
            get_string_as_long_double(obj, {"epoch", "EPOCH"}),
            get_string_as_long_double(obj, {"ec", "e", "EC"}),
            get_string_as_optional_long_double(obj, {"qr", "q", "QR"}),
            get_string_as_optional_long_double(obj, {"Tp", "TP"}),
            get_string_as_long_double(obj, {"om", "node", "OM"}),
            get_string_as_long_double(obj, {"w", "peri", "W"}),
            get_string_as_long_double(obj, {"in", "i", "IN"}),
            get_string_as_optional_long_double(obj, {"ma", "m", "MA", "M"}),
            get_string_as_optional_long_double(obj, {"a", "A"}),
            get_string_as_optional_long_double(obj, {"n", "N"}),
        };
    }

    void tag_invoke(const value_from_tag &, value &jv, const MovingTarget &target)
    {
        array alternates;
        for (auto const &name : target.alternate_names())
            alternates.emplace_back(name);

        jv = {
            {"designation", target.designation()},
            {"alternate_names", std::move(alternates)},
            {"small_body", target.small_body()},
            {"orbit", value_from(target.orbit())},
            {"moving_target_id", value_from(target.moving_target_id())},
        };
    }

    MovingTarget tag_invoke(const value_to_tag<MovingTarget> &, const value &jv)
    {
        if (!jv.if_object())
            throw ParseError("expected an object, got " +
                             std::string(sbsearch::json::to_string(jv.kind())));

        MovingTarget target{
            jv.at("designation").get_string(),
            value_to<optional<int64_t>>(jv.at("moving_target_id")),
            jv.at("small_body").get_bool(),
        };

        std::vector<std::string> names = value_to<vector<std::string>>(jv.at("alternate_names"));

        target.add_names(names.begin(), names.end());

        return target;
    }

    void tag_invoke(const value_from_tag &, value &jv, const Ephemeris::Point &point)
    {
        jv = {
            {"date", point.mjd},
            {"tmtp", value_from(point.tmtp)},
            {"ra", point.ra},
            {"dec", point.dec},
            {"mu", point.mu},
            {"mu_theta", point.mu_theta},
            {"unc_a", value_from(point.unc_a)},
            {"unc_b", value_from(point.unc_b)},
            {"unc_theta", value_from(point.unc_theta)},
            {"rh", point.rh},
            {"delta", point.delta},
            {"phase", point.phase},
            {"selong", value_from(point.selong)},
            {"true_anomaly", value_from(point.true_anomaly)},
            {"sangle", value_from(point.sangle)},
            {"vangle", value_from(point.vangle)},
            {"vmag", value_from(point.vmag)},
        };
    }

    Ephemeris::Point tag_invoke(const value_to_tag<Ephemeris::Point> &, const value &jv)
    {
        if (!jv.if_object())
            throw ParseError("expected an object, got " +
                             std::string(sbsearch::json::to_string(jv.kind())));

        double mjd;
        if (auto p = jv.at("date").if_string())
            mjd = Date(*p).mjd();
        else
            mjd = jv.at("date").get_double();

        return {
            mjd,
            value_to<optional<double>>(jv.at("tmtp")),
            jv.at("ra").get_double(),
            jv.at("dec").get_double(),
            jv.at("mu").get_double(),
            jv.at("mu_theta").get_double(),
            value_to<optional<double>>(jv.at("unc_a")),
            value_to<optional<double>>(jv.at("unc_b")),
            value_to<optional<double>>(jv.at("unc_theta")),
            jv.at("rh").get_double(),
            jv.at("delta").get_double(),
            jv.at("phase").get_double(),
            value_to<optional<double>>(jv.at("selong")),
            value_to<optional<double>>(jv.at("true_anomaly")),
            value_to<optional<double>>(jv.at("sangle")),
            value_to<optional<double>>(jv.at("vangle")),
            value_to<optional<double>>(jv.at("vmag")),
        };
    }

    void tag_invoke(const value_from_tag &, value &jv, const Ephemeris::Data &data)
    {
        jv.emplace_array();
        for (auto const &point : data)
            jv.as_array().emplace_back(value_from(point));
    }

    Ephemeris::Data tag_invoke(const value_to_tag<Ephemeris::Data> &, const value &jv)
    {
        if (!jv.if_array())
            throw ParseError("expected an array, got " +
                             std::string(sbsearch::json::to_string(jv.kind())));

        Ephemeris::Data data;
        int n = jv.as_array().size();
        data.reserve(n);
        for (int i = 0; i < n; i++)
            data.push_back(value_to<Ephemeris::Point>(jv.at(i)));
        return data;
    }

    void tag_invoke(const value_from_tag &, value &jv, const Ephemeris &eph)
    {
        jv.emplace_object();
        jv.as_object().emplace("target", value_from(eph.target()));
        jv.as_object().emplace("data", array{});

        for (auto const &point : eph.data())
        {
            object obj = value_from(point).as_object();
            jv.at("data").as_array().emplace_back(object{});
            for (auto const &[key, value] : obj)
            {
                if ((eph.format.date == Date::Format::Calendar) && (key == "date"))
                    jv.at("data").as_array().back().as_object().emplace("date", Date::MJDToCalendar(value.as_double()));
                else
                    jv.at("data").as_array().back().as_object().emplace(key, value);
            }
        }
    }

    Ephemeris tag_invoke(const value_to_tag<Ephemeris> &, const value &jv)
    {
        if (!jv.if_object())
            throw ParseError("expected an object, got " +
                             std::string(sbsearch::json::to_string(jv.kind())));

        return Ephemeris(value_to<MovingTarget>(jv.at("target")),
                         value_to<Ephemeris::Data>(jv.at("data")));
    }

    void tag_invoke(const value_from_tag &, value &jv, const sbsearch::Found &found)
    {
        jv.emplace_object();

        json::object obj = value_from(found.observation).as_object();
        for (auto const &[key, value] : obj)
            jv.as_object().emplace(key, value);

        obj = value_from(found.ephemeris.target()).as_object();
        for (auto const &[key, value] : obj)
            jv.as_object().emplace(key, value);

        // if found.ephemeris is a segment, interpolate it to observation mid-time.
        Ephemeris eph;
        if (found.ephemeris.num_vertices() > 1)
            eph = ephemeris::interpolate(found.ephemeris, found.observation.mjd_mid());
        else
            eph = found.ephemeris;

        obj = value_from(eph).at("data").at(0).as_object();
        for (auto const &[key, value] : obj)
            jv.as_object().emplace(key, value);
    }

    void tag_invoke(const value_from_tag &, value &jv, const sbsearch::Founds &founds)
    {
        jv.emplace_array();
        for (sbsearch::Found found : founds.data)
        {
            found.observation.format = founds.observation_format;
            found.ephemeris.format = founds.ephemeris_format;
            jv.as_array().emplace_back(value_from(found));
        }
    }

    void tag_invoke(const value_from_tag &, value &jv, const QueryInfo::Polygon &polygon)
    {
        jv.emplace_array();
        for (int i = 0; i < 4; i++)
            jv.as_array().emplace_back(array{polygon[i][0], polygon[i][1]});
    }
}

namespace sbsearch::json
{
    string_view to_string(boost::json::kind k)
    {
        switch (k)
        {
        case boost::json::kind::null:
            return "null";
        case boost::json::kind::bool_:
            return "boolean";
        case boost::json::kind::int64:
            return "int64";
        case boost::json::kind::uint64:
            return "uint64";
        case boost::json::kind::double_:
            return "double";
        case boost::json::kind::string:
            return "string";
        case boost::json::kind::array:
            return "array";
        case boost::json::kind::object:
            return "object";
        default:
            return "unknown";
        }
    }

    long double get_string_as_long_double(boost::json::object &obj,
                                          std::initializer_list<string_view> keys)
    {
        for (string_view key : keys)
            if (obj.contains(key))
            {
                if (auto p = obj[key].if_string())
                {
                    char *end{};
                    return std::strtold(p->data(), &end);
                }
                throw ValueError(string(key) + " is not a string");
            }

        // no keys were present
        throw KeyError(util::join(vector<string_view>(keys), ", "));
    };

    optional<long double> get_string_as_optional_long_double(boost::json::object &obj,
                                                             std::initializer_list<string_view> keys)
    {
        for (string_view key : keys)
            if (obj.contains(key))
                if (obj[key].is_null())
                    return std::nullopt;
                else
                    return get_string_as_long_double(obj, {key});

        // no more keys to try
        return std::nullopt;
    };
}
