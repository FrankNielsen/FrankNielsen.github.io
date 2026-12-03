import java.util.Random;

/**
 * Numerical companion to Section 5 of
 * "Dual-connection midpoint matrix means and their Gauss composition".
 *
 * Implements, on SPD(m) with the affine-invariant metric g_P(X,Y) = tr(P^{-1} X P^{-1} Y):
 *   - the arithmetic mean A, the harmonic mean H, the geometric mean G = P # Q,
 *   - the midpoint means A_alpha and M_alpha of the connections nabla^{(alpha)} and nabla^{(-alpha)},
 *         A_alpha(P,Q) = P^{1/2} f_alpha(S) P^{1/2},   M_alpha(P,Q) = P^{1/2} f_{-alpha}(S) P^{1/2},
 *         S = P^{-1/2} Q P^{-1/2},   f_alpha(S) = ((I + S^alpha)/2)^{1/alpha}  (f_0(S) = S^{1/2}),
 *   - the mean-type iteration (P_{n+1}, Q_{n+1}) = (A_alpha(P_n,Q_n), M_alpha(P_n,Q_n)).
 *
 * It checks numerically:
 *   (1) A_alpha(P,Q) = A_alpha(Q,P)                      (symmetry of the midpoint mean),
 *   (2) A_alpha(P,Q) # M_alpha(P,Q) = P # Q               (one-step invariance of M_g),
 *   (3) the iteration converges to P # Q, quadratically in the end,
 *   (4) alpha = 1 gives (A, H) and alpha = -1 gives (H, A),
 *   (5) the naive power means ((P^alpha + Q^alpha)/2)^{1/alpha} WITHOUT the congruence factors
 *       do NOT satisfy (2) when P and Q do not commute.
 *
 * Self-contained: symmetric eigendecomposition by cyclic Jacobi rotations, no external library.
 * Compile and run:  javac AlphaMeanIteration.java && java AlphaMeanIteration
 */
public class AlphaMeanIteration {

    // ------------------------------------------------------------------
    // Basic dense matrix operations (square matrices, double[][])
    // ------------------------------------------------------------------

    static double[][] identity(int m) {
        double[][] I = new double[m][m];
        for (int i = 0; i < m; i++) I[i][i] = 1.0;
        return I;
    }

    static double[][] multiply(double[][] X, double[][] Y) {
        int m = X.length;
        double[][] Z = new double[m][m];
        for (int i = 0; i < m; i++)
            for (int k = 0; k < m; k++) {
                double x = X[i][k];
                if (x == 0.0) continue;
                for (int j = 0; j < m; j++) Z[i][j] += x * Y[k][j];
            }
        return Z;
    }

    static double[][] add(double[][] X, double[][] Y) {
        int m = X.length;
        double[][] Z = new double[m][m];
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) Z[i][j] = X[i][j] + Y[i][j];
        return Z;
    }

    static double[][] subtract(double[][] X, double[][] Y) {
        int m = X.length;
        double[][] Z = new double[m][m];
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) Z[i][j] = X[i][j] - Y[i][j];
        return Z;
    }

    static double[][] scale(double c, double[][] X) {
        int m = X.length;
        double[][] Z = new double[m][m];
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) Z[i][j] = c * X[i][j];
        return Z;
    }

    static double[][] transpose(double[][] X) {
        int m = X.length;
        double[][] Z = new double[m][m];
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) Z[i][j] = X[j][i];
        return Z;
    }

    static double frobeniusNorm(double[][] X) {
        double s = 0.0;
        for (double[] row : X) for (double x : row) s += x * x;
        return Math.sqrt(s);
    }

    /** Symmetrize (X + X^T)/2, used only to remove rounding asymmetry. */
    static double[][] symmetrize(double[][] X) {
        return scale(0.5, add(X, transpose(X)));
    }

    // ------------------------------------------------------------------
    // Symmetric eigendecomposition by cyclic Jacobi rotations
    // ------------------------------------------------------------------

    /** Eigen-decomposition of a symmetric matrix: returns {eigenvalues (as 1 x m), eigenvectors V (columns)}. */
    static final class Eigen {
        final double[] values;
        final double[][] vectors; // columns are eigenvectors
        Eigen(double[] values, double[][] vectors) { this.values = values; this.vectors = vectors; }
    }

    static Eigen symmetricEigen(double[][] Xin) {
        int m = Xin.length;
        double[][] A = new double[m][m];
        for (int i = 0; i < m; i++) A[i] = Xin[i].clone();
        double[][] V = identity(m);
        for (int sweep = 0; sweep < 100; sweep++) {
            double off = 0.0;
            for (int i = 0; i < m; i++)
                for (int j = i + 1; j < m; j++) off += A[i][j] * A[i][j];
            if (off < 1e-30) break;
            for (int p = 0; p < m; p++) {
                for (int q = p + 1; q < m; q++) {
                    if (Math.abs(A[p][q]) < 1e-300) continue;
                    double theta = (A[q][q] - A[p][p]) / (2.0 * A[p][q]);
                    double t = Math.signum(theta) / (Math.abs(theta) + Math.sqrt(theta * theta + 1.0));
                    if (theta == 0.0) t = 1.0;
                    double c = 1.0 / Math.sqrt(t * t + 1.0), s = t * c;
                    for (int k = 0; k < m; k++) { // A <- J^T A J, rotating rows/columns p,q
                        double akp = A[k][p], akq = A[k][q];
                        A[k][p] = c * akp - s * akq;
                        A[k][q] = s * akp + c * akq;
                    }
                    for (int k = 0; k < m; k++) {
                        double apk = A[p][k], aqk = A[q][k];
                        A[p][k] = c * apk - s * aqk;
                        A[q][k] = s * apk + c * aqk;
                    }
                    for (int k = 0; k < m; k++) {
                        double vkp = V[k][p], vkq = V[k][q];
                        V[k][p] = c * vkp - s * vkq;
                        V[k][q] = s * vkp + c * vkq;
                    }
                }
            }
        }
        double[] w = new double[m];
        for (int i = 0; i < m; i++) w[i] = A[i][i];
        return new Eigen(w, V);
    }

    /** Apply a real function to the spectrum of a symmetric positive-definite matrix. */
    interface RealFunction { double apply(double x); }

    static double[][] spdFunction(double[][] X, RealFunction f) {
        Eigen e = symmetricEigen(symmetrize(X));
        int m = X.length;
        double[][] D = new double[m][m];
        for (int i = 0; i < m; i++) {
            if (e.values[i] <= 0.0)
                throw new IllegalArgumentException("matrix is not positive definite (eigenvalue " + e.values[i] + ")");
            D[i][i] = f.apply(e.values[i]);
        }
        return symmetrize(multiply(multiply(e.vectors, D), transpose(e.vectors)));
    }

    /** Principal power X^p of an SPD matrix. */
    static double[][] spdPower(double[][] X, double p) {
        return spdFunction(X, x -> Math.pow(x, p));
    }

    static double[][] inverse(double[][] X) { return spdPower(X, -1.0); }

    // ------------------------------------------------------------------
    // Matrix means of Section 5
    // ------------------------------------------------------------------

    /** Arithmetic mean A(P,Q) = (P+Q)/2: midpoint of the Euclidean connection. */
    static double[][] arithmeticMean(double[][] P, double[][] Q) {
        return scale(0.5, add(P, Q));
    }

    /** Harmonic mean H(P,Q) = 2 (P^{-1} + Q^{-1})^{-1}: midpoint of the g-dual of the Euclidean connection. */
    static double[][] harmonicMean(double[][] P, double[][] Q) {
        return scale(2.0, inverse(add(inverse(P), inverse(Q))));
    }

    /** Geometric mean P # Q = P^{1/2} (P^{-1/2} Q P^{-1/2})^{1/2} P^{1/2}: Levi-Civita midpoint. */
    static double[][] geometricMean(double[][] P, double[][] Q) {
        double[][] Ph = spdPower(P, 0.5), Pmh = spdPower(P, -0.5);
        double[][] S = multiply(multiply(Pmh, Q), Pmh);
        return multiply(multiply(Ph, spdPower(S, 0.5)), Ph);
    }

    /** f_alpha(S) = ((I + S^alpha)/2)^{1/alpha}, with f_0(S) = S^{1/2}. */
    static double[][] fAlpha(double[][] S, double alpha) {
        if (alpha == 0.0) return spdPower(S, 0.5);
        double[][] T = scale(0.5, add(identity(S.length), spdPower(S, alpha)));
        return spdPower(T, 1.0 / alpha);
    }

    /**
     * Midpoint mean A_alpha(P,Q) = P^{1/2} f_alpha(P^{-1/2} Q P^{-1/2}) P^{1/2} of the connection
     * nabla^{(alpha)} = nabla^g + alpha (nabla^E - nabla^g).
     * The dual midpoint mean is M_alpha(P,Q) = alphaMean(P, Q, -alpha).
     */
    static double[][] alphaMean(double[][] P, double[][] Q, double alpha) {
        double[][] Ph = spdPower(P, 0.5), Pmh = spdPower(P, -0.5);
        double[][] S = multiply(multiply(Pmh, Q), Pmh);
        return symmetrize(multiply(multiply(Ph, fAlpha(S, alpha)), Ph));
    }

    /** Naive matrix power mean ((P^alpha + Q^alpha)/2)^{1/alpha}, WITHOUT congruence factors (for comparison only). */
    static double[][] naivePowerMean(double[][] P, double[][] Q, double alpha) {
        if (alpha == 0.0) return geometricMean(P, Q);
        double[][] T = scale(0.5, add(spdPower(P, alpha), spdPower(Q, alpha)));
        return spdPower(T, 1.0 / alpha);
    }

    // ------------------------------------------------------------------
    // Gauss composition of (A_alpha, M_alpha)
    // ------------------------------------------------------------------

    static final class IterationResult {
        double[][] limit;
        double[] gaps;      // ||P_n - Q_n||_F for n = 0, 1, ..., iterations
        int iterations;
    }

    /** Runs (P_{n+1}, Q_{n+1}) = (A_alpha(P_n,Q_n), M_alpha(P_n,Q_n)) until ||P_n - Q_n||_F < tol. */
    static IterationResult gaussComposition(double[][] P0, double[][] Q0, double alpha, double tol, int maxIter) {
        double[][] P = P0, Q = Q0;
        double[] gaps = new double[maxIter + 1];
        int n = 0;
        gaps[0] = frobeniusNorm(subtract(P, Q));
        while (n < maxIter && gaps[n] > tol) {
            double[][] Pn = alphaMean(P, Q, alpha);
            double[][] Qn = alphaMean(P, Q, -alpha);   // M_alpha(P,Q): same P, Q, opposite sign of alpha
            P = Pn; Q = Qn; n++;
            gaps[n] = frobeniusNorm(subtract(P, Q));
        }
        IterationResult r = new IterationResult();
        r.limit = scale(0.5, add(P, Q));
        r.gaps = java.util.Arrays.copyOf(gaps, n + 1);
        r.iterations = n;
        return r;
    }

    // ------------------------------------------------------------------
    // Random SPD matrices
    // ------------------------------------------------------------------

    /** Random SPD matrix with eigenvalues log-uniform in [1, condition], random orthogonal eigenvectors. */
    static double[][] randomSpd(int m, double condition, Random rng) {
        // random orthogonal matrix by Gram-Schmidt on a Gaussian matrix
        double[][] G = new double[m][m];
        for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) G[i][j] = rng.nextGaussian();
        double[][] U = new double[m][m]; // columns orthonormal
        for (int j = 0; j < m; j++) {
            double[] v = new double[m];
            for (int i = 0; i < m; i++) v[i] = G[i][j];
            for (int k = 0; k < j; k++) {
                double dot = 0.0;
                for (int i = 0; i < m; i++) dot += U[i][k] * v[i];
                for (int i = 0; i < m; i++) v[i] -= dot * U[i][k];
            }
            double nrm = 0.0;
            for (int i = 0; i < m; i++) nrm += v[i] * v[i];
            nrm = Math.sqrt(nrm);
            for (int i = 0; i < m; i++) U[i][j] = v[i] / nrm;
        }
        double[][] D = new double[m][m];
        for (int i = 0; i < m; i++) D[i][i] = Math.exp(rng.nextDouble() * Math.log(condition));
        return symmetrize(multiply(multiply(U, D), transpose(U)));
    }

    // ------------------------------------------------------------------
    // Tests
    // ------------------------------------------------------------------

    public static void main(String[] args) {
        Random rng = new Random(2026);
        double[] alphas = {-3.0, -2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0, 3.0};
        int[] sizes = {2, 3, 5};

        for (int m : sizes) {
            double[][] P = randomSpd(m, 100.0, rng);
            double[][] Q = randomSpd(m, 100.0, rng);
            double[][] G = geometricMean(P, Q);
            System.out.printf("%n==== m = %d, ||P - Q||_F = %.3e, ||PQ - QP||_F = %.3e ====%n",
                    m, frobeniusNorm(subtract(P, Q)), frobeniusNorm(subtract(multiply(P, Q), multiply(Q, P))));

            // (4) alpha = +-1 recover the arithmetic and harmonic means
            System.out.printf("alpha= 1: ||A_1 - (P+Q)/2||  = %.2e,  ||M_1 - H|| = %.2e%n",
                    frobeniusNorm(subtract(alphaMean(P, Q, 1.0), arithmeticMean(P, Q))),
                    frobeniusNorm(subtract(alphaMean(P, Q, -1.0), harmonicMean(P, Q))));
            System.out.printf("alpha= 0: ||A_0 - P#Q||       = %.2e%n",
                    frobeniusNorm(subtract(alphaMean(P, Q, 0.0), G)));

            System.out.println(String.format("%6s | %9s | %9s | %9s | %4s | %s",
                    "alpha", "symmetry", "invariance", "limit err", "iter", "gaps ||P_n - Q_n||"));
            for (double alpha : alphas) {
                double[][] A = alphaMean(P, Q, alpha);
                double[][] M = alphaMean(P, Q, -alpha);
                // (1) symmetry in (P,Q)
                double sym = frobeniusNorm(subtract(A, alphaMean(Q, P, alpha)));
                // (2) one-step invariance of the geometric mean
                double inv = frobeniusNorm(subtract(geometricMean(A, M), G));
                // (3) convergence of the Gauss composition to P # Q
                IterationResult r = gaussComposition(P, Q, alpha, 1e-12, 60);
                double lim = frobeniusNorm(subtract(r.limit, G));
                StringBuilder sb = new StringBuilder();
                for (int n = 0; n < r.gaps.length && n < 8; n++) sb.append(String.format("%.1e ", r.gaps[n]));
                System.out.println(String.format("%6.1f | %9.2e | %9.2e | %9.2e | %4d | %s",
                        alpha, sym, inv, lim, r.iterations, sb));
            }

            // (5) the naive power means without congruence factors fail the invariance
            System.out.println("Naive ((P^a+Q^a)/2)^{1/a} paired with a -> -a (no congruence factors):");
            for (double alpha : new double[]{0.5, 2.0, 3.0}) {
                double[][] A = naivePowerMean(P, Q, alpha);
                double[][] M = naivePowerMean(P, Q, -alpha);
                System.out.printf("   alpha=%4.1f: ||naiveA # naiveM - P#Q|| = %.2e%n",
                        alpha, frobeniusNorm(subtract(geometricMean(A, M), G)));
            }
        }
    }
}
