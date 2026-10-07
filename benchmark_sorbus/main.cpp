
#include <chrono>
#include <ctime>
#include <iostream>
#include <vector>
#include <cmath>

#include <mpi.h>

#include "eigenexa-iface.h"
#include "scalapack-iface.h"

using namespace std;


int intDiv(int n, int iProc, int nProcs)
{
    if (iProc < n % nProcs)
        return n / nProcs + 1;
    else
        return n / nProcs;
}

void genBlock(vector<double> &block, int logicalW, int logicalH, int physicalW, int physicalH)
{
    size_t n = (size_t)physicalW * (size_t)physicalH;
    block.resize(n);
    for (size_t i = 0; i < (size_t)logicalW; ++i)
    {
        for (size_t j = 0; j < (size_t)logicalH; ++j)
        {
            // Symmetry of the matrix is not retained here, because the only purpose of this test now is benchmarking
            // the performance.
            block[i * (size_t)physicalH + j] = (double)(rand() % 10000) / 10000.0;
        }
    }
}

int main(int argc, char **argv)
{
    const int n = 10'000;

    MPI_Comm comm = MPI_COMM_WORLD;

    int status;

    int rank, numProcs;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_MULTIPLE, &status);
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &numProcs);

    eigen_init(MPI_Comm_c2f(comm), "C");

    int gridW = (int)sqrt(numProcs);
    int gridX = rank / gridW;
    int gridY = rank % gridW;

    int logicalW = intDiv(n, gridX, gridW);
    int logicalH = intDiv(n, gridY, gridW);

    int physicalW, physicalH;
    eigen_get_matdims(n, &physicalW, &physicalH, 48, 128, 'O');

    vector<double> matrixBlock;
    genBlock(matrixBlock, logicalW, logicalH, physicalW, physicalH);

    vector<double> eigenVectorsBlock((size_t)physicalW * (size_t)physicalH);

    vector<double> eigenValus(n);

    auto timeStart = chrono::high_resolution_clock::now();

    eigen_sx(n, n,
             matrixBlock.data(), physicalW,
             eigenValus.data(),
             eigenVectorsBlock.data(), physicalW,
             48, 128, 'A');

    auto timeEnd = chrono::high_resolution_clock::now();
    int resultTime = (int)chrono::duration_cast<chrono::milliseconds>(timeEnd - timeStart).count();
    cout << "Time elapsed: " << resultTime << " ms" << endl;

    eigen_free(0);
    MPI_Finalize();
    return 0;
}
