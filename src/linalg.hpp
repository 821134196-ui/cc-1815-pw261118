#ifndef THINPLATE_LINALG_HPP
#define THINPLATE_LINALG_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace tp {

using Vec = std::vector<double>;
using Mat = std::vector<std::vector<double>>;

inline Mat matZeros(int r, int c) { return Mat(r, Vec(c, 0.0)); }

inline Vec matVec(const Mat& A, const Vec& x) {
    const int r = static_cast<int>(A.size());
    const int c = r ? static_cast<int>(A[0].size()) : 0;
    Vec y(r, 0.0);
    for (int i = 0; i < r; ++i) {
        double s = 0.0;
        for (int j = 0; j < c; ++j) s += A[i][j] * x[j];
        y[i] = s;
    }
    return y;
}

inline Mat transpose(const Mat& A) {
    const int r = static_cast<int>(A.size());
    const int c = r ? static_cast<int>(A[0].size()) : 0;
    Mat At = matZeros(c, r);
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < c; ++j) At[j][i] = A[i][j];
    return At;
}

inline Mat matMul(const Mat& A, const Mat& B) {
    const int r = static_cast<int>(A.size());
    const int k = static_cast<int>(A[0].size());
    const int c = static_cast<int>(B[0].size());
    Mat C = matZeros(r, c);
    for (int i = 0; i < r; ++i)
        for (int p = 0; p < k; ++p) {
            const double aip = A[i][p];
            if (aip == 0.0) continue;
            for (int j = 0; j < c; ++j) C[i][j] += aip * B[p][j];
        }
    return C;
}

inline double trapz(const Vec& x, const Vec& y) {
    double s = 0.0;
    for (std::size_t i = 1; i < x.size(); ++i)
        s += 0.5 * (y[i - 1] + y[i]) * (x[i] - x[i - 1]);
    return s;
}

// 循环 Jacobi 特征分解（仅用于小规模 n<=64 的对称矩阵）。
// 返回特征值（升序），evecs 的第 j 列是对应特征向量。
inline void jacobiEigen(const Mat& A0, Vec& vals, Mat& evecs,
                        int maxSweeps = 200, double tol = 1e-14) {
    const int n = static_cast<int>(A0.size());
    Mat A = A0;
    evecs = matZeros(n, n);
    for (int i = 0; i < n; ++i) evecs[i][i] = 1.0;

    for (int sweep = 0; sweep < maxSweeps; ++sweep) {
        double off = 0.0;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q) off += A[p][q] * A[p][q];
        if (off <= tol * tol) break;

        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                double apq = A[p][q];
                if (std::fabs(apq) < 1e-300) continue;
                double app = A[p][p], aqq = A[q][q];
                double tau = (aqq - app) / (2.0 * apq);
                double t = (tau >= 0.0 ? 1.0 : -1.0) /
                           (std::fabs(tau) + std::sqrt(1.0 + tau * tau));
                double c = 1.0 / std::sqrt(1.0 + t * t);
                double s = t * c;

                for (int k = 0; k < n; ++k) {
                    double akp = A[k][p], akq = A[k][q];
                    A[k][p] = c * akp - s * akq;
                    A[k][q] = s * akp + c * akq;
                }
                for (int k = 0; k < n; ++k) {
                    double apk = A[p][k], aqk = A[q][k];
                    A[p][k] = c * apk - s * aqk;
                    A[q][k] = s * apk + c * aqk;
                }
                for (int k = 0; k < n; ++k) {
                    double ekp = evecs[k][p], ekq = evecs[k][q];
                    evecs[k][p] = c * ekp - s * ekq;
                    evecs[k][q] = s * ekp + c * ekq;
                }
            }
        }
    }

    vals.assign(n, 0.0);
    for (int i = 0; i < n; ++i) vals[i] = A[i][i];

    // 按特征值升序重排。
    Vec idx(n);
    for (int i = 0; i < n; ++i) idx[i] = static_cast<double>(i);
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            if (vals[static_cast<int>(idx[i])] > vals[static_cast<int>(idx[j])])
                std::swap(idx[i], idx[j]);

    Vec sortedVals(n);
    Mat sortedVecs = matZeros(n, n);
    for (int j = 0; j < n; ++j) {
        int src = static_cast<int>(idx[j]);
        sortedVals[j] = vals[src];
        for (int i = 0; i < n; ++i) sortedVecs[i][j] = evecs[i][src];
    }
    vals = std::move(sortedVals);
    evecs = std::move(sortedVecs);
}

struct SvdResult {
    Vec s;    // 奇异值，降序
    Mat U;    // m x n 近似左奇异向量（仅保留 s>0 的列）
    Mat Vt;   // n x n，V 的转置（行）
    int rank = 0;
};

// 对 m x n（m>=n）矩阵做 SVD，基于 A^T A 的 Jacobi 特征分解。
inline SvdResult svdEconomy(const Mat& A, double rankTol = 1e-10) {
    const int m = static_cast<int>(A.size());
    const int n = static_cast<int>(A[0].size());
    Mat AtA = matMul(transpose(A), A);
    Vec eig;
    Mat V;
    jacobiEigen(AtA, eig, V);  // 升序

    SvdResult res;
    res.s.assign(n, 0.0);
    Mat Vt = matZeros(n, n);
    Vec singular(n, 0.0);
    for (int j = 0; j < n; ++j) {
        double lambda = std::max(0.0, eig[n - 1 - j]);
        singular[j] = std::sqrt(lambda);
        for (int i = 0; i < n; ++i) Vt[j][i] = V[i][n - 1 - j];
    }
    double smax = singular.empty() ? 0.0 : singular[0];
    double threshold = rankTol * std::max(1.0, smax);
    int rank = 0;
    for (int j = 0; j < n; ++j) {
        if (singular[j] > threshold) ++rank;
        else break;
    }
    res.rank = rank;
    res.s = singular;
    res.Vt = Vt;
    res.U = matZeros(m, rank);
    for (int j = 0; j < rank; ++j) {
        for (int i = 0; i < m; ++i) {
            double u = 0.0;
            for (int k = 0; k < n; ++k) u += A[i][k] * Vt[j][k];
            res.U[i][j] = u / singular[j];
        }
    }
    return res;
}

}  // namespace tp

#endif
