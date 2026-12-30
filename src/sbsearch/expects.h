#ifndef EXPECTS_H_
#define EXPECTS_H_

namespace sbsearch
{
    template <typename T>
    void expects(const bool condition, T throwable)
    {
        if (!condition)
            throw throwable;
    }
}

#endif // EXPECTS_H_
