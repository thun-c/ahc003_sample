#pragma once
#ifndef MATRIX_HPP
#define MATRIX_HPP
#include <cassert>
#include <cmath>
#include <random>
#include <array>

template <int H, int W>
struct alignas(std::min(int(sizeof(double)) * H * W, 64)) Matrix
{
    double data[H][W] = {};

    constexpr double operator()(int y, int x) const
    {
        assert(0 <= y);
        assert(0 <= x);
        assert(y < H);
        assert(x < W);
        return data[y][x];
    }

    constexpr double &operator()(int y, int x)
    {
        assert(0 <= y);
        assert(0 <= x);
        assert(y < H);
        assert(x < W);
        return data[y][x];
    }

    constexpr double operator()(int i) const
    {
        if constexpr (W == 1)
        {
            return (*this)(i, 0);
        }
        else
        {
            static_assert(H == 1);
            return (*this)(0, i);
        }
    }

    constexpr double &operator()(int i)
    {
        if constexpr (W == 1)
        {
            return (*this)(i, 0);
        }
        else
        {
            static_assert(H == 1);
            return (*this)(0, i);
        }
    }

    constexpr Matrix<H, W> &operator+=(const Matrix<H, W> &a)
    {
        for (int y = 0; y < H; y++)
        {
            for (int x = 0; x < W; x++)
            {
                (*this)(y, x) += a(y, x);
            }
        }
        return *this;
    }

    constexpr Matrix<H, W> &operator-=(const Matrix<H, W> &a)
    {
        for (int y = 0; y < H; y++)
        {
            for (int x = 0; x < W; x++)
            {
                (*this)(y, x) -= a(y, x);
            }
        }
        return *this;
    }

    friend constexpr Matrix<H, W> operator+(Matrix<H, W> a, const Matrix<H, W> &b)
    {
        return a += b;
    }

    friend constexpr Matrix<H, W> operator-(Matrix<H, W> a, const Matrix<H, W> &b)
    {
        return a -= b;
    }

    friend constexpr Matrix<H, W> operator-(const Matrix<H, W> &a)
    {
        Matrix<H, W> ret;
        for (int y = 0; y < H; y++)
        {
            for (int x = 0; x < W; x++)
            {
                ret(y, x) = -a(y, x);
            }
        }
        return ret;
    }

    template <int L>
    friend constexpr Matrix<H, L> operator*(const Matrix<H, W> &a, const Matrix<W, L> &b)
    {
        Matrix<H, L> ret;
        for (int y = 0; y < H; y++)
        {
            for (int x = 0; x < L; x++)
            {
                double sum = 0;
                for (int k = 0; k < W; k++)
                {
                    sum += a(y, k) * b(k, x);
                }
                ret(y, x) = sum;
            }
        }
        return ret;
    }

    constexpr Matrix<W, H> T() const
    {
        Matrix<W, H> ret;
        for (int y = 0; y < W; y++)
        {
            for (int x = 0; x < H; x++)
            {
                ret(y, x) = (*this)(x, y);
            }
        }
        return ret;
    }
};

Matrix<1, 1> inv(const Matrix<1, 1> &a) { return {{{1.0f / a(0, 0)}}}; }
double det(const Matrix<1, 1> &a) { return a(0, 0); }
double det(const Matrix<2, 2> &a) { return a(0, 0) * a(1, 1) - a(0, 1) * a(1, 0); }
Matrix<2, 2> inv(const Matrix<2, 2> &a)
{
    double d = det(a);
    return Matrix<2, 2>{{{a(1, 1) / d, -a(0, 1) / d}, {-a(1, 0) / d, a(0, 0) / d}}};
}
Matrix<2, 2> llt(const Matrix<2, 2> &a)
{
    return Matrix<2, 2>{{{std::sqrt(a(0, 0)), 0},
                         {a(1, 0) / std::sqrt(a(0, 0)), std::sqrt(a(1, 1) - a(1, 0) * a(1, 0) / a(0, 0))}}};
}

template <int N, class Rng>
Matrix<N, 1> rand_normal(Rng &rng)
{
    Matrix<N, 1> ret = {};
    for (int i = 0; i < N; i++)
    {
        ret(i) = std::normal_distribution{}(rng);
    }
    return ret;
}
#endif