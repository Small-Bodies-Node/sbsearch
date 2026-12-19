#include <cinttypes>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

#include "sbsearch/config.h"
#include "sbsearch/exceptions.h"
#include "sbsearch/json.h"
#include "sbsearch/moving_target.h"
#include "sbsearch/orbital_elements.h"
#include "sbsearch/util/string.h"

using std::optional;
using std::string;
using std::string_view;

namespace sbsearch
{
    MovingTarget::MovingTarget(string_view designation, const bool small_body)
    {
        designation_ = designation;
        small_body_ = small_body;
    }

    MovingTarget::MovingTarget(string_view designation, const optional<int64_t> moving_target_id, const bool small_body)
    {
        designation_ = designation;
        moving_target_id_ = moving_target_id;
        small_body_ = small_body;
    }

    MovingTarget::MovingTarget(string_view designation, const OrbitalElements &orbit)
    {
        designation_ = designation;
        orbit_ = orbit;
    }

    MovingTarget::MovingTarget(const MovingTarget &other)
    {
        designation_ = other.designation_;
        alternate_names_ = set<string>(other.alternate_names_);
        moving_target_id_ = other.moving_target_id_;
        small_body_ = other.small_body_;
        orbit_ = other.orbit_;
    }

    bool MovingTarget::operator==(const MovingTarget &other) const
    {
        return ((moving_target_id_ == other.moving_target_id_) &&
                (designation_ == other.designation_) &&
                (alternate_names_ == other.alternate_names_) &&
                (small_body_ == other.small_body_) &&
                (orbit_ == other.orbit_));
    }

    bool MovingTarget::operator!=(const MovingTarget &other) const
    {
        return !(*this == other);
    }

    string MovingTarget::to_string() const
    {
        string alt_names = util::join<string>({alternate_names_.begin(), alternate_names_.end()}, ", ");
        string id = moving_target_id_ ? std::to_string(moving_target_id_.value()) : "null";
        string s = designation_ + " (ID=" + id + "; " +
                   (alt_names.size() == 0 ? "" : alt_names + "; ") +
                   "small body=" + (small_body_ ? "true" : "false") + "; " +
                   "orbit=" + (orbit_ ? "true" : "false") + ")";
        return s;
    }

    std::ostream &operator<<(std::ostream &os, const MovingTarget &target)
    {
        os << target.to_string();
        return os;
    }

    void MovingTarget::designation(const string &designation)
    {
        // avoid having one name in two places
        alternate_names_.erase(designation);
        designation_ = designation;
    };

    void MovingTarget::add_name(const string &name, const bool primary)
    {
        if (primary)
        {
            // if already designated, move designation to the alternates
            if (designation_ != "" && designation_ != name)
                alternate_names_.insert(designation_);

            designation_ = name;
        }
        else
            alternate_names_.insert(name);
    }
}

namespace boost::json
{
    void tag_invoke(const value_from_tag &, value &jv, const sbsearch::MovingTarget &target)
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

    sbsearch::MovingTarget tag_invoke(const value_to_tag<sbsearch::MovingTarget> &, const value &jv)
    {
        if (!jv.if_object())
            throw sbsearch::ParseError("expected an object, got " +
                                       std::string(sbsearch::json::to_string(jv.kind())));

        sbsearch::MovingTarget target{
            jv.at("designation").get_string(),
            value_to<optional<int64_t>>(jv.at("moving_target_id")),
            jv.at("small_body").get_bool(),
        };

        std::vector<std::string> names = value_to<vector<std::string>>(jv.at("alternate_names"));
        target.add_names(names.begin(), names.end());

        target.orbit(value_to<sbsearch::OrbitalElements>(jv.at("orbit")));

        return target;
    }
}