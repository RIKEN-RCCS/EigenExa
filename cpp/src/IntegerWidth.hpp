/**
 * @file IntegerWidth.hpp
 * @brief Checks that the linked LAPACK, BLACS and ScaLAPACK use the integers
 *        the library was built for (Lapack::Int; doc/C++PORT.md, D32).
 *
 * An LP64 library linked with ILP64 libraries, or the other way round, does
 * not fail cleanly: 32-bit arguments read as 64-bit ones take garbage in
 * their upper half, and a 32-bit integer returned where 64 bits are read
 * (idamax_) does too (step 7.2: an ILP64 build linked with LP64 MKL crashed
 * in the divide-and-conquer). The checks call one routine of each library
 * whose integer outputs go into 8-byte slots filled with a marker: a 32-bit
 * library writes the first 4 bytes of a slot, a 64-bit one all 8. Inputs sit
 * in 8-byte slots whose upper half is 0, so that a library of either width
 * reads the same values. Safe with either width; little-endian machines.
 */
#pragma once

#include "Lapack.hpp"

#include <mpi.h>

#include <string>

namespace EigenExa
{

/// The integer width of the linked libraries (static members only).
class IntegerWidth
{
private:
    /// One integer argument: 8 bytes, whatever the library's width.
    struct alignas(8) Slot
    {
        unsigned char bytes[8];
    };

    /// The marker of the bytes not written.
    static constexpr unsigned char kMarker = 0xA5;

    /// A slot full of markers (an output).
    static Slot marked();

    /// A slot holding @p value at its start and 0 in its other bytes (an input).
    static Slot holding(Lapack::Int value);

    /// The slot as the library's integer argument.
    static Lapack::Int *argument(Slot &slot);

    /// Whether any of the bytes @p first .. @p last - 1 of @p slot was written.
    static bool written(const Slot &slot, int first, int last);

    /// Fails (Log::fail) if @p bytes (0: unknown) differs from sizeof(Lapack::Int).
    static void require(int bytes, const std::string &library, MPI_Comm comm);

protected:
    /// Bytes per integer of the linked LAPACK (ILAVER); 0 if it wrote nothing.
    static int lapackBytes();

    /// Bytes per integer of the linked BLACS (BLACS_PINFO); 0 if it wrote nothing.
    static int blacsBytes();

    /// Bytes per integer of the linked ScaLAPACK (DESCINIT on @p context); 0 if it wrote nothing.
    static int scalapackBytes(Lapack::Int context);

public:
    IntegerWidth() = delete;

    /**
     * @brief LAPACK and BLACS: before the first BLACS call (ProcessGrid).
     *        Fails through Log::fail on a mismatch.
     */
    static void checkLapackAndBlacs(MPI_Comm comm);

    /**
     * @brief ScaLAPACK, on the BLACS grid @p context (ProcessGrid, after
     *        BLACS_GRIDINIT). Fails through Log::fail on a mismatch.
     */
    static void checkScalapack(Lapack::Int context, MPI_Comm comm);
};

}  // namespace EigenExa
