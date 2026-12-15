# Intro

Here are two codebases (repositories): `../EigenExa` and `../pmrrr`.

*EigenExa*, a library for solving eigenproblems with huge matrices.
This library is dedicated to CPU clusters. It uses MPI, OpenMP, and is initially written in Fortran.
It achieves excellent performance. I (Kon) use it in my scentific HPC projects and I am really impressed.
According to my tests, it reaches approximately 30% of peak performance on the cluster.
This library is opensource (I forked it from the official repo, https://github.com/RIKEN-RCCS/EigenExa/),
and the license permits me to play around, modify the code, and use the modified version in my projects.

Even though EigenExa is the fastest eigensolver in the world, I think, there is still some space for optimisations.

# C++ Port

I already ported it to C++ (using AI) and fixed the issue that the internal buffers were indexed by `int32`,
so their size was limited and I could not use all available cluster memory efficiently.
Now, all indexing is `int64` and the library is compiled with full ILP64 support.
The documentation of that porting and fixing is in `EigenExa/cpp/doc/C++PORT.md`.

# Optimisation Ideas

In the `C++PORT.md`, there is "Phase 8" indicated, that is related to optimisations,
were AI agent and I collected the ideas we came up with during the development of the C++ port.

But I also have one more idea, which feasibility is not yet fully clear to me.
EigenExa uses the following transformation chain: it takes a dense square matrix as input,
applies Householder transformations to it to bring it to the pentadiagonal form,
then solves eigenproblem for that pentadiagonal matrix using the divide-and-conquer algorithm,
and then applies the backtransformation to eigenvectors.
Normally, eigensolvers do it through the threediagonal form, and the distinctiveness of EigenExa is pentadiagonal.
That approach speeds up processing. For threediagonal matrices,
there is an excellent algorithm called MRRR, which is known as a "Holy Grail" for eigenproblems,
as it ensures both higher speed and higher accuracy.
This algorithm is implemented in the `../pmrrr` repository, which I also patched to support `int64` indexing.
So, my idea is, that it might be possible to adapt MRRR to pentadiagonal form,
so that it can replace divide-and-conquer in EigenExa, making the library even faster.

# Tasks

Could you please:

1. Analyse the codebase and the optimisation ideas listed in Phase 8 in `C++PORT.md` and share your thoughts,
   whether they make sense and whether there are some other things to optimise for speed, which won't hurt the accuracy.
2. Analyse, whether MRRR (or at least some ideas behind it) can be adapted to pentadiagonal matrix,
   so that divide-and-conquer can be replaced.

Important note: first, let's plan everything before actually coding something.

# Code of Conduct

1. All the architectural decisions should be dicussed with Kon and documented in `optimisation.md`.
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
