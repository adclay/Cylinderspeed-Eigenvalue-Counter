import java.util.Scanner;

public class Main {
    // Returns an int[] of length n in which eigenvalues[i] is the number of eigenvalues equal to i.
    // Using an int[] should be fairly good for handling cross-sections with high degeneracy.
    public static int[] getSumOfSquares(int d, int n) {
        int[] eigenvalues = new int[n];

        if (d < 1) {
            return null;
        } else if (d == 1) {
            for (int i = 1; i * i < n; i++) {
                eigenvalues[i * i] += 1;
            }
        } else {
            for (int i = 1; i * i < n; i++) {
                int[] subTerm = getSumOfSquares(d - 1, n - i * i);

                for (int j = 1; j < subTerm.length; j++) {
                    eigenvalues[i * i + j] += subTerm[j];
                }
            }
        }

        return eigenvalues;
    }

    // Applies Newton's method to find the eigenvalue of Omega.
    public static double Newton(double k, double sigmaSquared, double b, double aleph, double epsilon) {
        double phi = Math.atan(aleph * Math.sqrt((sigmaSquared * b * b / ((k*k + k + 1.0 / 4.0) * Math.PI * Math.PI) - 1) / (1 + b*b))); // initial guess for phi

        double oldphi;
        do {
            oldphi = phi;
            double temp = Math.sqrt(aleph*aleph * Math.cos(phi)*Math.cos(phi) + (1 + b*b) * Math.sin(phi)*Math.sin(phi));
            phi -= (phi + (k + 1.0/2.0) * Math.PI - Math.sqrt(sigmaSquared) * b * aleph * Math.cos(phi) / temp) / (1 + Math.sqrt(sigmaSquared) * b * (1 + b*b) * aleph * Math.sin(phi) / (temp*temp*temp));
        } while (oldphi - phi > epsilon);

        return (sigmaSquared + Math.pow(phi + (k + 1.0/2.0)*Math.PI, 2)) / (1 + b*b);
    }

    // Calculates \frac1{2 \pi} \int_1^{1 + b^2} \frac{u^{d/2} - \frac1{d + 1}}{\sqrt{1 + b^2 - u}} du
    public static double calculateIntegral(double b, double d) { // TODO I think this is wrong
        double F = 1;
        double term = 1;
        for (int n = 0; Math.abs(term) > 1e-100; n++) {
            term = term * (1./2. + n) * (1. + d/2. + n) / (2. + d/2. + n) / (n + 1.) / (1. + b*b);
            F += term;
            n++;
        }
        return ((Math.sqrt(Math.PI) * Math.pow(1. + b*b, 1. + d/2.) / GammaFunction.gamma((d + 3.) / 2.) - F / GammaFunction.gamma(2. + d / 2.)) * GammaFunction.gamma(1. + d/2.) / Math.sqrt(1. + b*b) - 2. * b / (1. + d)) / 2. / Math.PI;
    }

    public static void main(String[] args) {
        // Input constants:
        double b = 0.7;
        double aleph = 1.5;
        int d = 2; // dimension of Y

        // t values to display
        int N = 5000; // number of t values to display
        int maxT = 1000000; // maximum t value to display
        float[] tArray = new float[N];
        for (int i = 1; i <= N; i++) tArray[i - 1] = (float) maxT * i / N;

        // Asks user for theoretical delta value
        Scanner s = new Scanner(System.in);
        System.out.print("Enter predicted \u03B4(\u221E): ");
        double delta = s.nextDouble();
        System.out.println();

        double startTime = System.currentTimeMillis();

        int[] eigenvalues = getSumOfSquares(d, (int) Math.ceil((1 + b*b) * maxT));
        Counter[] cArray = new Counter[tArray.length];
        for (int i = 0; i < cArray.length; i++) cArray[i] = new Counter(tArray[i]);

        for (int sigmaSquared = 1; sigmaSquared < eigenvalues.length; sigmaSquared++) {
            int degeneracy = eigenvalues[sigmaSquared];
            if (degeneracy == 0) continue;

            int Nj = (int) Math.ceil(b * Math.sqrt(sigmaSquared) / Math.PI - 1.0 / 2.0);
            double[] lambdaSquared = new double[1 + (int) Math.floor(Math.sqrt((1 + b * b) * maxT - sigmaSquared) / Math.PI)];

            for (int i = 0; i < tArray.length; i++) {
                Counter c = cArray[i];
                if (sigmaSquared >= (1 + b * b) * c.t) continue;

                if (sigmaSquared < c.t) { // Counts the number of eigenvalues if sigma is in the linear region.
                    c.YL += degeneracy;
                    c.OL += (long) Nj * degeneracy;
                } else { // Counts the number of eigenvalues that are less than t for sigma in the nonlinear region.
                    c.YN += degeneracy;

                    // All the eigenvalues with 0 <= k < k^* are less than t.
                    // All of the eigenvalues with k > k^* are greater than t.
                    // The eigenvalue with k = k may or may not be less than t.
                    int k = (int) Math.floor(Math.sqrt((1 + b * b) * c.t - sigmaSquared) / Math.PI);
                    c.ONSK += (long) k * degeneracy;

                    if (k >= Nj) {
                        // Determine if the k = k eigenvalue exists.
                    } else if (sigmaSquared + (k*k + k + 1.0 / 4.0) * Math.PI * Math.PI >= (1 + b * b) * c.t) {
                        // Determine if the k = k eigenvalue must be greater than t.
                    } else { // Determine if the k = k eigenvalue happens to be greater than t.
                        if (lambdaSquared[k] == 0) lambdaSquared[k] = Newton(k, sigmaSquared, b, aleph, 1e-10);
                        if (lambdaSquared[k] < c.t) c.ONEK += degeneracy;
                    } // end if
                } // end if
            } // end for
        } // end for

        // Calculates the theoretical asymptotic coefficients
        double C1 = 1 / Math.pow(2,d) / GammaFunction.gamma(d/2. + 1) * Math.pow(Math.PI, d / 2.);
        double C2 = -1.; // TODO this is only for d = 2
        double K1 = 2 * C1 / 3. / Math.PI * b * (1 + b*b); // TODO this is only for d = 2
        double K2 = C2 / 2. / Math.PI * (1 + b*b) * Math.atan(b) - C1 * (Math.pow(1 + b*b, d/2.) - 1) * (1./2. - delta); // TODO this is only for d = 2

        double endTime = System.currentTimeMillis();

        // Summary:
        System.out.format("Date: %s%n", java.time.LocalDate.now());
        System.out.format("Time: %s%n", java.time.LocalTime.now());
        System.out.format("Program lasted " + (endTime - startTime) + " milliseconds.%n%n");

        System.out.format("b: %.4f%n", b);
        System.out.format("aleph: %.4f%n", aleph);
        System.out.format("d: %d%n%n", d);

        System.out.format("C1: %.20f%n", C1);
        System.out.format("C2: %.20f%n", C2);
        System.out.format("K1: %.20f%n", K1);
        System.out.format("K2: %.20f%n%n", K2);

        System.out.format("%10s | %12sY%12s | %24sOmega%24s | %7sDelta%8s | %17sAsymptotics%17s |%n", "", "", "", "", "", "", "", "", "");
        System.out.format("     t     |    Linear   |  Nonlinear  |    Total    |    Linear   |   Small k   |    Edge k   |  Actual | difference |  1st Order  |  Ratio  |  2nd Order  |  Ratio  |%n");

        for (Counter c : cArray) {
            double firstOrderPrediction = K1 * Math.pow(c.t, (d + 1.) / 2.);
            double secondOrderPrediction = K2 * Math.pow(c.t, d / 2.);
            System.out.format("%10.0f | %11d | %11d | %11d | %11d | %11d | %11d | %1.5f | %10.7f | %11d | %1.5f | %11d | %1.5f |%n",
                    c.t,
                    c.YL,
                    c.YN,
                    c.OL + c.ONSK + c.ONEK,
                    c.OL,
                    c.ONSK,
                    c.ONEK,
                    c.ONEK / (float) c.YN,
                    c.ONEK / (float) c.YN - delta,
                    (long) firstOrderPrediction,
                    firstOrderPrediction / (c.OL + c.ONSK + c.ONEK),
                    (long) secondOrderPrediction,
                    secondOrderPrediction / (c.OL + c.ONSK + c.ONEK - firstOrderPrediction));
        }
    }
}
