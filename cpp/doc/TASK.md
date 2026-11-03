# Intro

This is *EigenExa*, a library for solving eigenproblems with huge matrices.
This library is dedicated to CPU clusters. It uses MPI, OpenMP, and is written in Fortran.
It achieves excellent performance. I (Kon) use it in my scentific HPC projects and I am really impressed.
According to my tests, it reaches approximately 30% of peak performance on the cluster.
However, there are some issues I would like to improve.
This library is opensource (I forked it from the official repo, https://github.com/RIKEN-RCCS/EigenExa/),
and the license permits me to play around, modify the code, and use the modified version in my projects.

# Benchmark

I have small benchmark that I use to test the performance locally.
It is in `benchmark_sorbus/main.cpp`.
My projects are in C++, hence this usage example is in C++ as well.

# Issues

Despite its brilliant performance, from the arcitectural point of view, EigenExa looks awful.
Nothing is commented/documented, the function and variable names are not descriptive,
and the code structure looks like a mess.
And of course, Fortran as a language is not the most readable one by construction.

That would not be a problem if there were no problems in the code I'd like to fix.

The main problem is, that EigenExa uses `int32` to index internal arrays.
To deal with huge matrices, it requires slicing them into blocks and processes the blocks in different processes
(potentially, on the different cluster nodes) -- just like ScaLAPACK does.

However, indexing things with `int32` poses severe restrictions on the number of processes, which I need to involve
into solving my eigenproblem. And even if the memory of my cluster nodes would permit me handle certain sizes of
blocks, `int32` indexing forces me to use more nodes than I actually could have used with `int64` indexing.
That, in turn, poses larger requests of computing resources, and at some point I run out of my quota.

So, I dream about switching from `int32` to `int64`, but simple compilation with `ILP64` does not help as all the MPI
calls are bound to `int32`.

Another issue is the size of the library and its structure. I use only the pentadiagonal solver, `eigen_sx`,
and from what I have seen in the code, I guess there is much more things which I never use nor need.
Of course, those "dead" things do not hurt, but I am still thinking of a lightweight subset.

Moreover, the current version of EigenExa crashes on the `benchmark_sorbus/main.cpp`, if `n > 10000` and number of
processes is 4.
That was *not* the case on the older versions (which were taken from RIKEN website, and not from GitHub).
I did not investigate the exact cause of the crash, but for smaller cases, it works correctly.
The crash looks like the `int` overflow, but, for example, for `n = 11000` that should not yet be the case,
but the crash already happens.

# Task

An ambitious task is to port the pentadiagonal solver (`eigen_sx`) to C++ with the full support of `int64` indexing,
retaining its original performance, but improving the architecture.

# Requirement

The interface of the library should be as simple as possible.
Not more complicated, as it is now:
```
eigen_init(...);
eigen_get_matdims(...);
eigen_sx(...);
eigen_free(...);
```

Important note: the library should rely on the MPI communicator provides from outside (just like now),
because in the real projects, it is a part of much more complicated machinary, where it works in an isolated
communicator parallel with other things.

Obscure parameters of `eigen_get_matdims` and `eigen_sx` calls (constants 48, 128, 'O', 'C') should very probably be
hidden inside. Though, `eigen_get_matdims` per se call itself seems to be inevitable,
as it tells how much padding should be reserved to avoid cache thrashing.

# Testing

For testing, it seems to be a good idea to compare the eigenproblem solution (eigenvalues and eigenvectors) with the
ones calculated in Python using `numpy.linalg.eigh` (for small cases).

For benchmark and smoke tests, something similar to `benchmark_sorbus/main.cpp` can be used.

# Coding Style

1. Curly brackets for scopes should be in the new lines. Exception: one-line inlined class methods.
2. There should be no orphaned functions in namespaces: all helper functions should be members of classes.
   Exception: bridges with LAPACK and Fortran version of EigenExa.
3. No one function should ever be reimplemented in the final code base. If only a private function from one class is
   needed somewhere else, it should be refactored out to a helper class (depends on the context) and reused.
4. No testing code should leak into the main code base. Everything related to the tests always should stay in `tests`.
   If some counter/access/change is needed to test something for some class, the class should be inherited inside of
   `tests`. The only allowed change in the main codebase because of tests is making certain class fields `protected`
   instead of keeping them `private`.

# Code of Conduct

1. All the architectural decisions should be dicussed with Kon and documented in `docs/C++PORT.md`.
2. As Kon has strong background in math and numerics, he will keep track of the development. He also has to fully
   understand the code and be able to maintain it once it is ready, also without AI assistants.
   So, all the tasks along the way should be granulated into observable and testable pices.
3. Each change should be reviewed by Kon, and he is the only one who commits to git.
4. Keep your tasks and changes **small and observable**.
   By doing a step from the roadmap, if something does not go smoothly
   (crashing, deadlocking, reporting wrong/unexpected results), and **3** fixing attempts did not bring you to success,
   **abort and report to Kon**. The rule of thumb: inference should not take longer than 30 minutes of wall-clock time.
   If you are about to run a test that might take long in your sandbox, think twice: Kon always can run it for you
   on a **MUCH** (orders of magnitude) powerful machine. It is completely OK to subdivide the roadmap step in case of
   difficulties rather than trying to finish it at any cost.
5. You do not need to fix everything by your own.
   Discussing problems with Kon is completely OK and desired way to proceed.
