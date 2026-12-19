#ifndef SBS_TO_JSON_H_
#define SBS_TO_JSON_H_

#include <initializer_list>
#include <optional>
#include <string_view>
#include <boost/json.hpp>

#include "sbsearch/config.h"

using std::optional;
using std::string_view;

namespace sbsearch::json
{
    // Get a string representation of a JSON value kind.
    string_view to_string(boost::json::kind k);

    // Get a string value from obj[key] and convert it to a long double.
    //
    // Optionally try other keys if the first is not present.
    //
    // Throws sbsearch::KeyError if the keys are not present.  ValueError if a
    // key is present but not a string.
    long double get_string_as_long_double(boost::json::object &obj,
                                          std::initializer_list<string_view> keys);

    // Get a string or null value from obj[key] and convert it to an
    // optional<long double>.
    //
    // Optionally try other keys if the first is not present.
    //
    // Throws sbsearch::KeyError if the keys are not present.
    optional<long double> get_string_as_optional_long_double(boost::json::object &obj,
                                                             std::initializer_list<string_view> keys);
}

#endif