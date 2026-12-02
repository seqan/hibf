// SPDX-FileCopyrightText: 2006-2026, Knut Reinert & Freie Universität Berlin
// SPDX-FileCopyrightText: 2016-2026, Knut Reinert & MPI für molekulare Genetik
// SPDX-License-Identifier: BSD-3-Clause

#include <gtest/gtest.h> // for Message, TestPartResult, AssertionResult, CmpHelperGE, EXPECT_TRUE, CmpHelper...

#include <algorithm>   // for max
#include <chrono>      // for operator""ms
#include <cstddef>     // for size_t
#include <string>      // for basic_string
#include <string_view> // for basic_string_view
#include <thread>      // for sleep_for, jthread
#include <type_traits> // for is_copy_assignable_v, is_copy_constructible_v, is_default_constructible_v
#include <vector>      // for vector

#include <hibf/misc/timer.hpp> // for concurrent_timer, serial_timer

static inline void waste_time()
{
    using namespace std::chrono_literals;
    std::this_thread::sleep_for(1ms);
}

template <typename t>
using timer_test = ::testing::Test;

using test_types = ::testing::Types<seqan::hibf::serial_timer, seqan::hibf::concurrent_timer>;

TYPED_TEST_SUITE(timer_test, test_types);

TYPED_TEST(timer_test, concepts)
{
    EXPECT_TRUE(std::is_default_constructible_v<TypeParam>);
    EXPECT_TRUE(std::is_copy_constructible_v<TypeParam>);
    EXPECT_TRUE(std::is_move_constructible_v<TypeParam>);
    EXPECT_TRUE(std::is_copy_assignable_v<TypeParam>);
    EXPECT_TRUE(std::is_move_assignable_v<TypeParam>);
    EXPECT_TRUE(std::is_destructible_v<TypeParam>);
}

#ifndef NDEBUG
TYPED_TEST(timer_test, assertions)
{
    TypeParam timer{};
    EXPECT_DEATH(timer.stop(), "stop_point >= start_point");
    EXPECT_DEATH(timer.avg_in_seconds(), "count(\\.load\\(\\))? > 0u");
}
#endif

TYPED_TEST(timer_test, in_seconds)
{
    TypeParam timer{};
    EXPECT_EQ(timer.in_seconds(), 0.0);
    timer.start();
    waste_time();
    timer.stop();
    double const first_time = timer.in_seconds();
    EXPECT_GE(first_time, 0.001);

    timer.start();
    waste_time();
    timer.stop();
    double const second_time = timer.in_seconds();
    EXPECT_GE(second_time, 0.002);
    EXPECT_GT(second_time, first_time);
}

TYPED_TEST(timer_test, max_in_seconds)
{
    TypeParam timer{};
    timer.start();
    timer.stop();
    double const first_max = timer.max_in_seconds();
    EXPECT_GE(first_max, 0.0);
    EXPECT_EQ(first_max, timer.in_seconds());

    timer.start();
    waste_time();
    timer.stop();
    double const second_max = timer.max_in_seconds();
    EXPECT_GT(second_max, first_max);
}

TYPED_TEST(timer_test, avg_in_seconds)
{
    TypeParam timer{};
    timer.start();
    timer.stop();
    double const first_avg = timer.avg_in_seconds();
    EXPECT_GE(first_avg, 0.0);
    EXPECT_EQ(first_avg, timer.in_seconds());

    timer.start();
    waste_time();
    timer.stop();
    double const second_avg = timer.avg_in_seconds();
    EXPECT_EQ(second_avg, timer.in_seconds() / 2.0);
    EXPECT_GT(second_avg, first_avg);
}

TYPED_TEST(timer_test, add)
{
    TypeParam timer{};

    seqan::hibf::serial_timer timer2{};
    timer2.start();
    waste_time();
    timer2.stop();

    seqan::hibf::concurrent_timer timer3{};
    timer3.start();
    waste_time();
    timer3.stop();

    EXPECT_EQ(timer.in_seconds(), 0.0);

    timer += timer2;
    EXPECT_GE(timer.in_seconds(), 0.001);

    timer += timer3;
    EXPECT_GE(timer.in_seconds(), 0.002);
}

TYPED_TEST(timer_test, merge)
{
    // Two timers with two time intervals each.
    auto make_timer = []<typename timer_t>(timer_t timer)
    {
        timer.start();
        timer.stop();
        timer.start();
        waste_time();
        timer.stop();
        return timer;
    };

    TypeParam const timer1 = make_timer(TypeParam{});
    seqan::hibf::serial_timer const timer2 = make_timer(seqan::hibf::serial_timer{});
    seqan::hibf::concurrent_timer const timer3 = make_timer(seqan::hibf::concurrent_timer{});

    auto check = [&](auto const & other)
    {
        // merge: Four time intervals. The maximum is the maximum of both timers.
        TypeParam merged = timer1;
        merged.merge(other);
        EXPECT_DOUBLE_EQ(merged.in_seconds(), timer1.in_seconds() + other.in_seconds());
        EXPECT_EQ(merged.max_in_seconds(), std::max(timer1.max_in_seconds(), other.max_in_seconds()));
        EXPECT_DOUBLE_EQ(merged.avg_in_seconds(), merged.in_seconds() / 4.0);

        // operator+=: Three time intervals. The total time of `other` is one time interval.
        TypeParam added = timer1;
        added += other;
        EXPECT_DOUBLE_EQ(added.in_seconds(), merged.in_seconds());
        EXPECT_EQ(added.max_in_seconds(), std::max(timer1.max_in_seconds(), other.in_seconds()));
        EXPECT_DOUBLE_EQ(added.avg_in_seconds(), added.in_seconds() / 3.0);
    };

    check(timer2);
    check(timer3);
}

TYPED_TEST(timer_test, merge_into_empty)
{
    seqan::hibf::serial_timer other{};
    other.start();
    waste_time();
    other.stop();

    TypeParam timer{};
    timer.merge(other);
    EXPECT_EQ(timer.in_seconds(), other.in_seconds());
    EXPECT_EQ(timer.max_in_seconds(), other.max_in_seconds());
    EXPECT_EQ(timer.avg_in_seconds(), other.avg_in_seconds()); // One time interval; would fail the assertion otherwise.

    // Merging a timer without time intervals changes nothing.
    timer.merge(TypeParam{});
    EXPECT_EQ(timer.in_seconds(), other.in_seconds());
    EXPECT_EQ(timer.max_in_seconds(), other.max_in_seconds());
    EXPECT_EQ(timer.avg_in_seconds(), other.avg_in_seconds());
}

TEST(concurrent_timer_test, merge_is_thread_safe)
{
    size_t const number_of_threads{8u};
    size_t const merges_per_thread{1000u};

    seqan::hibf::serial_timer other{};
    other.start();
    other.stop();
    other.start();
    other.stop();

    seqan::hibf::concurrent_timer timer{};
    {
        std::vector<std::jthread> threads{};
        for (size_t i = 0; i < number_of_threads; ++i)
            threads.emplace_back(
                [&]()
                {
                    for (size_t j = 0; j < merges_per_thread; ++j)
                        timer.merge(other);
                });
    }

    double const merges = number_of_threads * merges_per_thread;
    EXPECT_DOUBLE_EQ(timer.in_seconds(), merges * other.in_seconds());
    EXPECT_EQ(timer.max_in_seconds(), other.max_in_seconds());
    // Two time intervals per merge.
    EXPECT_DOUBLE_EQ(timer.avg_in_seconds(), timer.in_seconds() / (2.0 * merges));
}

TYPED_TEST(timer_test, comparison)
{
    TypeParam timer1{};
    seqan::hibf::serial_timer timer2{};
    seqan::hibf::concurrent_timer timer3{};
    EXPECT_TRUE(timer1 == timer2);
    EXPECT_TRUE(timer1 == timer3);
}
