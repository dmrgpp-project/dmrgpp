#include <PsimagLite/LanczosCore.h>
#include <PsimagLite/ParametersForSolver.h>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <vector>

namespace {
using Vector = std::vector<double>;

struct TestMatrix {
	size_t rows() const { return 3; }

	void matrixVectorProduct(Vector& out, const Vector& in) const
	{
		out[0] += in[1];
		out[1] += in[0] + 2 * in[1];
		out[2] += 3 * in[1];
	}
};

struct DiagonalMatrix {
	size_t rows() const { return 8; }
	void   matrixVectorProduct(Vector& out, const Vector& in) const
	{
		for (size_t i = 0; i < rows(); ++i)
			out[i] += (i + 1) * in[i];
	}
};

using Storage = PsimagLite::LanczosVectors<TestMatrix, Vector>;
}

TEST_CASE("Lanczos storage starts empty and preserves saved columns", "[LanczosIncrementalStorage]")
{
	TestMatrix matrix;
	Storage    storage(matrix, true, 128, false);
	storage.prepareMemory(3, 128, true);
	CHECK(storage.rows() == 3);
	CHECK(storage.cols() == 0);

	const Vector first { 1, 2, 3 };
	const Vector second { 4, 5, 6 };
	storage.saveVector(first, 0);
	REQUIRE(storage.cols() >= 1);
	storage.saveVector(second, 1);
	REQUIRE(storage.cols() >= 2);
	storage.resize(2);
	REQUIRE(storage.rows() == 3);
	REQUIRE(storage.cols() == 2);
	for (size_t i = 0; i < 3; ++i) {
		CHECK(storage.data(i, 0) == first[i]);
		CHECK(storage.data(i, 1) == second[i]);
	}
	const auto& result = *storage.data();
	CHECK(&result(1, 0) == &result(0, 0) + 1);
	CHECK(&result(0, 1) == &result(0, 0) + 3);
}

TEST_CASE("Lanczos reorthogonalizes against saved columns", "[LanczosIncrementalStorage]")
{
	TestMatrix matrix;
	Storage    storage(matrix, true, 128, true);
	storage.prepareMemory(3, 128, true);
	Vector v0 { 1, 0, 0 };
	Vector v1 { 0, 1, 0 };
	Vector v2(3, 0);
	storage.saveVector(v0, 0);
	storage.saveVector(v1, 1);
	Storage::TridiagonalMatrixType ab;
	ab.resize(3, 0);
	storage.oneStepDecomposition(v0, v1, v2, ab, 1);
	CHECK(ab.a(1) == Catch::Approx(2));
	CHECK(ab.b(2) == Catch::Approx(std::sqrt(10.0)));
	CHECK(v2[0] == Catch::Approx(0).margin(1e-12));
	CHECK(v2[1] == Catch::Approx(0).margin(1e-12));
	CHECK(v2[2] == Catch::Approx(1));
}

TEST_CASE("Lanczos storage grows and can be reused after a swap", "[LanczosIncrementalStorage]")
{
	TestMatrix matrix;
	Storage    storage(matrix, true, 128, false);
	storage.prepareMemory(3, 128, true);
	for (size_t j = 0; j < 128; ++j) {
		storage.saveVector(Vector { double(j), double(j + 1), double(j + 2) }, j);
		REQUIRE(storage.cols() == j + 1);
	}
	Storage::DenseMatrixType result;
	storage.data()->swap(result);
	REQUIRE(result.cols() == 128);
	for (size_t j = 0; j < 128; ++j)
		CHECK(result(2, j) == double(j + 2));

	storage.prepareMemory(3, 128, true);
	CHECK(storage.cols() == 0);
	storage.saveVector(Vector { 7, 8, 9 }, 0);
	CHECK(storage.data(2, 0) == 9);
}

TEST_CASE("Lanczos storage leaves fixed allocation available", "[LanczosIncrementalStorage]")
{
	TestMatrix matrix;
	Storage    storage(matrix, true, 4, false);
	storage.prepareMemory(3, 4);
	CHECK(storage.cols() == 4);
	storage.saveVector(Vector { 7, 8, 9 }, 2);
	CHECK(storage.data(2, 2) == 9);
}

TEST_CASE("Lanczos decomposition returns the vectors actually used", "[LanczosIncrementalStorage]")
{
	DiagonalMatrix                          matrix;
	PsimagLite::ParametersForSolver<double> params;
	params.steps      = 8;
	params.minSteps   = 0;
	params.lotaMemory = true;
	for (bool early : { true, false }) {
		params.tolerance = early ? 100.0 : -1.0;
		PsimagLite::LanczosCore<decltype(params), DiagonalMatrix, Vector> core(
		    matrix, params, false);
		PsimagLite::TridiagonalMatrix<double> ab;
		core.decomposition(Vector(8, 1.0), ab, 1);
		PsimagLite::Matrix<double> basis;
		core.lanczosVectorsSwap(basis);
		CHECK(basis.rows() == 8);
		CHECK(basis.cols() == (early ? 2 : 8));
		CHECK(ab.size() == basis.cols());
		CHECK(ab.a(0) == Catch::Approx(4.5));
		for (size_t j = 0; j < basis.cols(); ++j) {
			double norm = 0;
			for (size_t i = 0; i < basis.rows(); ++i)
				norm += basis(i, j) * basis(i, j);
			CHECK(norm == Catch::Approx(1).margin(1e-10));
		}
	}
}
