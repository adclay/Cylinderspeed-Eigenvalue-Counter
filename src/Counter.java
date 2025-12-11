public class Counter {
    public float t; // we want to find how many eigenvalues Omega has less than t

    public long YL = 0; // Y linear
    public long YN = 0; // Y nonlinear

    public long OL = 0; // Omega linear
    public long ONSK = 0; // Omega nonlinear small k
    public long ONEK = 0; // Omega nonlinear edge k

    public Counter(float t) {
        this.t = t;
    }
}
