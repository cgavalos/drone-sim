#ifndef INTERPOLATION_HPP_
#define INTERPOLATION_HPP_

// a   -   b
// q->
template <class T> T linear(T a, T b, T q)
{
	return a + (b - a) * q;
}

template <class T> T quality(T v, T l, T h)
{
	return (v - l) / (h - l);
}

#endif