#ifndef SBSEARCH_UNITS_CORE_H_
#define SBSEARCH_UNITS_CORE_H_

#include <cmath>

#include "sbsearch/constants.h"

namespace sbsearch::units
{
    enum Angular
    {
        rad,
        deg,
        arcmin,
        arcsec,
        hour
    };

    template <typename T>
    constexpr double value(const T unit)
    {
        if (std::is_same_v<Angular, T>)
        {
            switch (unit)
            {
            case rad:
                return 2 * M_PI;
            case deg:
                return 360;
            case arcmin:
                return 21'600;
            case arcsec:
                return 1'296'000;
            case hour:
                return 24;
            default:
                throw std::logic_error("Unsupported Angular unit");
            }
        }
    }

    template <typename T>
    constexpr double convert(const T from_unit, const T to_unit)
    {
        return (from_unit == to_unit) ? 1 : value(to_unit) / value(from_unit);
    }
}

#endif