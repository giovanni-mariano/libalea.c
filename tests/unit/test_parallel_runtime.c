// SPDX-FileCopyrightText: 2026 Giovanni MARIANO
//
// SPDX-License-Identifier: MPL-2.0

#include "alea_test.h"
#include "alea.h"
#include "util/alea_parallel.h"

#include <float.h>
#include <string.h>

#if !defined(_WIN32)
#include <pthread.h>
#include <signal.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

typedef struct count_context {
    size_t counts[4];
} count_context_t;

static int count_range(void* opaque, size_t worker_index,
                       size_t begin, size_t end) {
    count_context_t* context = opaque;
    if (worker_index >= 4) return -1;
    context->counts[worker_index] += end - begin;
    return 0;
}

static size_t count_total(const count_context_t* context) {
    return context->counts[0] + context->counts[1] +
           context->counts[2] + context->counts[3];
}

TEST(runtime_reuses_bounded_executor) {
    int configured = alea_parallel_set_threads(4);
    ASSERT(configured == 0 || configured == -1);
    size_t worker_limit = alea_parallel_enabled() ? 4u : 1u;
    size_t expected_workers = 0;

    count_context_t context = {{0}};
    for (size_t iteration = 0; iteration < 10000; iteration++) {
        size_t actual_workers = 0;
        ASSERT_EQ(alea_parallel_for(
            64, 1, 4, ALEA_PARALLEL_DYNAMIC, count_range, &context,
            &actual_workers), ALEA_PARALLEL_OK);
        if (iteration == 0) {
            ASSERT(actual_workers >= 1);
            ASSERT(actual_workers <= worker_limit);
            expected_workers = actual_workers;
        }
        ASSERT_EQ(actual_workers, expected_workers);
    }
    ASSERT_EQ(count_total(&context), 640000);
    ASSERT_EQ(alea_parallel_set_threads(2),
              alea_parallel_enabled() ? -1 : 0);
}

#if defined(__MINGW32__) && (defined(__i386__) || defined(__x86_64__)) && \
    LDBL_MANT_DIG == 64 && !defined(TINYPAR_NO_THREADS)
enum { X87_PRECISION_MASK = 0x0300, X87_ROUNDING_MASK = 0x0c00 };

static unsigned short read_x87_control_word(void) {
    unsigned short word;
    __asm__ __volatile__("fnstcw %0" : "=m"(word) : : "memory");
    return word;
}

static void write_x87_control_word(unsigned short word) {
    __asm__ __volatile__("fldcw %0" : : "m"(word) : "memory");
}

typedef struct {
    unsigned short worker_word;
    int fail_worker;
} x87_check_t;

static int record_x87_control_word(void* opaque, size_t worker, size_t begin, size_t end) {
    (void)begin;
    (void)end;
    x87_check_t* check = opaque;
    if (worker == 0) return 0;
    check->worker_word = read_x87_control_word();
    return check->fail_worker;
}

TEST(runtime_propagates_caller_x87_precision) {
    /* A filtered run needs a team too. Leave an existing executor in place. */
    (void)alea_parallel_set_threads(2);
    if (alea_parallel_max_workers() < 2) SKIP("two workers required");

    const unsigned short original = read_x87_control_word();
    /* 53-bit/nearest, 64-bit/downward, 64-bit/nearest after the failed job. */
    const unsigned short controls[] = {0x0200, 0x0700, 0x0300};
    unsigned short worker_other_bits = 0;
    for (size_t i = 0; i < sizeof(controls)/sizeof(*controls); ++i) {
        const unsigned short caller_word = (original & ~(X87_PRECISION_MASK | X87_ROUNDING_MASK)) |
                                           controls[i];
        x87_check_t reused = {.fail_worker = i == 1};
        x87_check_t independent = {.fail_worker = reused.fail_worker};
        size_t workers = 0;

        write_x87_control_word(caller_word);
        const alea_parallel_status_t reused_status = alea_parallel_for(
            2, 1, 2, ALEA_PARALLEL_STATIC_BLOCK, record_x87_control_word, &reused, &workers);
        const unsigned short after_reused = read_x87_control_word();

        write_x87_control_word(caller_word);
        const alea_parallel_status_t independent_status = alea_parallel_for_independent(
            2, 1, record_x87_control_word, &independent);
        const unsigned short after_independent = read_x87_control_word();
        write_x87_control_word(original);

        const alea_parallel_status_t expected = reused.fail_worker
            ? ALEA_PARALLEL_CALLBACK_FAILED : ALEA_PARALLEL_OK;
        ASSERT_EQ(workers, 2);
        ASSERT_EQ(reused_status, expected);
        ASSERT_EQ(independent_status, expected);
        ASSERT_EQ(after_reused, caller_word);
        ASSERT_EQ(after_independent, caller_word);
        ASSERT_EQ(reused.worker_word & X87_PRECISION_MASK, caller_word & X87_PRECISION_MASK);
        ASSERT_EQ(independent.worker_word & X87_PRECISION_MASK, caller_word & X87_PRECISION_MASK);
        if (i == 0) worker_other_bits = reused.worker_word & ~X87_PRECISION_MASK;
        ASSERT_EQ(reused.worker_word & ~X87_PRECISION_MASK, worker_other_bits);
    }
}
#endif

typedef struct nested_context {
    unsigned char visits[4][17];
    size_t inner_workers[4];
    int failed[4];
} nested_context_t;

static int mark_nested(void* opaque, size_t worker_index,
                       size_t begin, size_t end) {
    unsigned char* visits = opaque;
    if (worker_index != 0) return -1;
    for (size_t i = begin; i < end; i++) visits[i]++;
    return 0;
}

static int run_nested(void* opaque, size_t worker_index,
                      size_t begin, size_t end) {
    nested_context_t* context = opaque;
    (void)begin;
    (void)end;
    if (worker_index >= 4) return -1;
    alea_parallel_status_t status = alea_parallel_for(
        17, 1, 4, ALEA_PARALLEL_DYNAMIC, mark_nested,
        context->visits[worker_index], &context->inner_workers[worker_index]);
    if (status != ALEA_PARALLEL_OK) {
        context->failed[worker_index] = 1;
        return -1;
    }
    return 0;
}

TEST(runtime_nested_submission_is_serial) {
    nested_context_t context;
    memset(&context, 0, sizeof(context));
    size_t outer_workers = 0;
    ASSERT_EQ(alea_parallel_for(
        4, 1, 4, ALEA_PARALLEL_STATIC_BLOCK, run_nested, &context,
        &outer_workers), ALEA_PARALLEL_OK);
    for (size_t worker = 0; worker < outer_workers; worker++) {
        ASSERT_EQ(context.failed[worker], 0);
        ASSERT_EQ(context.inner_workers[worker], 1);
        for (size_t item = 0; item < 17; item++)
            ASSERT_EQ(context.visits[worker][item], 1);
    }

    memset(&context, 0, sizeof(context));
    ASSERT_EQ(alea_parallel_for(
        1, 1, 1, ALEA_PARALLEL_STATIC_BLOCK, run_nested, &context,
        &outer_workers), ALEA_PARALLEL_OK);
    ASSERT_EQ(outer_workers, 1);
    ASSERT_EQ(context.inner_workers[0], 1);
    for (size_t item = 0; item < 17; item++)
        ASSERT_EQ(context.visits[0][item], 1);
}

#if !defined(_WIN32)
typedef struct submit_context {
    count_context_t count;
    alea_parallel_status_t status;
} submit_context_t;

static void* submit_job(void* opaque) {
    submit_context_t* context = opaque;
    size_t actual_workers = 0;
    context->status = alea_parallel_for(
        10000, 17, 4, ALEA_PARALLEL_DYNAMIC, count_range, &context->count,
        &actual_workers);
    return NULL;
}

TEST(runtime_serializes_concurrent_submitters) {
    if (!alea_parallel_enabled()) SKIP("native worker backend disabled");

    submit_context_t contexts[2] = {
        { {{0}}, ALEA_PARALLEL_INVALID_ARGUMENT },
        { {{0}}, ALEA_PARALLEL_INVALID_ARGUMENT }
    };
    pthread_t threads[2];
    ASSERT_EQ(pthread_create(&threads[0], NULL, submit_job, &contexts[0]), 0);
    ASSERT_EQ(pthread_create(&threads[1], NULL, submit_job, &contexts[1]), 0);
    ASSERT_EQ(pthread_join(threads[0], NULL), 0);
    ASSERT_EQ(pthread_join(threads[1], NULL), 0);
    for (size_t i = 0; i < 2; i++) {
        ASSERT_EQ(contexts[i].status, ALEA_PARALLEL_OK);
        ASSERT_EQ(count_total(&contexts[i].count), 10000);
    }
}

/* mode: 0 = _exit, 1 = exit, 2 = no reuse, 3 = fork again before reuse. */
static void check_post_fork_executor(int mode) {
    if (!alea_parallel_enabled()) SKIP("native worker backend disabled");

    count_context_t parent_context = {{0}};
    ASSERT_EQ(alea_parallel_for(
        64, 1, 4, ALEA_PARALLEL_DYNAMIC, count_range, &parent_context, NULL),
        ALEA_PARALLEL_OK);
    ASSERT_EQ(count_total(&parent_context), 64);

    fflush(NULL);
    pid_t child = fork();
    ASSERT(child >= 0);
    if (child == 0) {
        alarm(5);
        if (mode == 2) exit(0);
        if (mode == 3) {
            pid_t grandchild = fork();
            if (grandchild < 0) exit(1);
            if (grandchild == 0) exit(0);
            int grandchild_status = 0;
            if (waitpid(grandchild, &grandchild_status, 0) != grandchild ||
                !WIFEXITED(grandchild_status) ||
                WEXITSTATUS(grandchild_status) != 0) exit(1);
        }
        count_context_t child_context = {{0}};
        alea_parallel_status_t status = alea_parallel_for(
            64, 1, 4, ALEA_PARALLEL_DYNAMIC,
            count_range, &child_context, NULL);
        int result = status == ALEA_PARALLEL_OK &&
                     count_total(&child_context) == 64 ? 0 : 1;
        /* Exercise atexit cleanup as well as immediate process termination. */
        if (mode != 0) exit(result);
        _exit(result);
    }

    int status = 0;
    ASSERT_EQ(waitpid(child, &status, 0), child);
    ASSERT(WIFEXITED(status));
    ASSERT_EQ(WEXITSTATUS(status), 0);

    memset(&parent_context, 0, sizeof(parent_context));
    ASSERT_EQ(alea_parallel_for(
        64, 1, 4, ALEA_PARALLEL_DYNAMIC, count_range, &parent_context, NULL),
        ALEA_PARALLEL_OK);
    ASSERT_EQ(count_total(&parent_context), 64);
}

TEST(runtime_recreates_executor_in_post_fork_child) {
    check_post_fork_executor(0);
}

TEST(runtime_cleans_executor_in_post_fork_child) {
    check_post_fork_executor(1);
}

TEST(runtime_cleans_inherited_executor_without_child_reuse) {
    check_post_fork_executor(2);
}

TEST(runtime_preserves_pending_cleanup_across_second_fork) {
    check_post_fork_executor(3);
}
#endif

TEST_MAIN()
