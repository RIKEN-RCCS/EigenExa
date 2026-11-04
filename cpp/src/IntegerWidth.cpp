/**
 * @file IntegerWidth.cpp
 * @brief Checks the integer width of the linked libraries (see IntegerWidth.hpp).
 */
#include "IntegerWidth.hpp"

#include "EigenExa/Log.hpp"

#include <cstring>

namespace EigenExa
{

IntegerWidth::Slot IntegerWidth::marked()
{
    Slot slot{};
    std::memset(slot.bytes, kMarker, sizeof(slot.bytes));
    return slot;
}

IntegerWidth::Slot IntegerWidth::holding(Lapack::Int value)
{
    Slot slot{};
    std::memcpy(slot.bytes, &value, sizeof(value));
    return slot;
}

Lapack::Int *IntegerWidth::argument(Slot &slot)
{
    return reinterpret_cast<Lapack::Int *>(slot.bytes);
}

bool IntegerWidth::written(const Slot &slot, int first, int last)
{
    for (int k = first; k < last; ++k)
    {
        if (slot.bytes[k] != kMarker)
        {
            return true;
        }
    }
    return false;
}

int IntegerWidth::lapackBytes()
{
    // The major version (3) is written as 4 or 8 bytes.
    Slot major = marked(), minor = marked(), patch = marked();
    ilaver_(argument(major), argument(minor), argument(patch));
    return written(major, 4, 8) ? 8 : (written(major, 0, 4) ? 4 : 0);
}

int IntegerWidth::blacsBytes()
{
    // The number of processes (at least 1) is written as 4 or 8 bytes.
    Slot rank = marked(), processes = marked();
    blacs_pinfo_(argument(rank), argument(processes));
    return written(processes, 4, 8) ? 8 : (written(processes, 0, 4) ? 4 : 0);
}

int IntegerWidth::scalapackBytes(Lapack::Int context)
{
    // A 1 x 1 matrix in blocks of 1 on process (0, 0), local leading
    // dimension 1. The descriptor's 9 integers take 36 bytes (4 bytes each)
    // or 72: a 32-bit library leaves the last four slots unwritten.
    Slot descriptor[9];
    for (Slot &slot : descriptor)
    {
        slot = marked();
    }
    Slot one = holding(1), zero = holding(0), ictxt = holding(context), info = marked();
    descinit_(argument(descriptor[0]), argument(one), argument(one), argument(one), argument(one), argument(zero),
              argument(zero), argument(ictxt), argument(one), argument(info));
    return written(descriptor[8], 0, 8) ? 8 : (written(descriptor[0], 0, 8) ? 4 : 0);
}

void IntegerWidth::require(int bytes, const std::string &library, MPI_Comm comm)
{
    constexpr int expected = static_cast<int>(sizeof(Lapack::Int));
    if (bytes == 0 || bytes == expected)
    {
        return;
    }
    const std::string built = expected == 8 ? "64-bit integers (ILP64)" : "32-bit integers (LP64)";
    const std::string linked = bytes == 8 ? "64-bit integers (ILP64)" : "32-bit integers (LP64)";
    const std::string fix = expected == 8 ? "link the ILP64 libraries (with MKL: the _ilp64 ones)"
                                          : "link the LP64 libraries (with MKL: the _lp64 ones)";
    Log::fail("EigenExa::PentaSolver was built for BLAS/LAPACK/ScaLAPACK with " + built + ", but the linked " +
                  library + " uses " + linked + ": " + fix + ", or use a build of the library for " + linked +
                  " (EIGENEXA_ILP64)",
              comm, 1);
}

void IntegerWidth::checkLapackAndBlacs(MPI_Comm comm)
{
    require(lapackBytes(), "LAPACK", comm);
    require(blacsBytes(), "BLACS", comm);
}

void IntegerWidth::checkScalapack(Lapack::Int context, MPI_Comm comm)
{
    require(scalapackBytes(context), "ScaLAPACK", comm);
}

}  // namespace EigenExa
