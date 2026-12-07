# Method

## Limits from replicates

n replicate results of a blank or of a low-level sample, in concentration units, with standard deviation s.

    LOD = 3 s
    LOQ = 10 s
    MDL = t(0.99, n − 1) · s

The factors 3 and 10 are the widely used convention of the IUPAC and the Eurachem guide *The Fitness for Purpose of Analytical Methods*. The MDL is the method detection limit as defined by the U.S. Environmental Protection Agency in 40 CFR Part 136, Appendix B, where t is the one-sided 99% value of Student's t (3.143 for seven replicates).

## Limits from a calibration

Least-squares line signal = a + b · concentration through n points, with residual standard deviation

    s = √( Σ (y_i − a − b x_i)² / (n − 2) )

    LOD = 3.3 s / b
    LOQ = 10 s / b

This is the calibration approach of the ICH guideline Q2 on the validation of analytical procedures.

## Recovery

    spike recovery (%)               = 100 · (measured − background) / amount added
    reference-material recovery (%)  = 100 · measured / certified value

For n recoveries with mean R̄ and standard deviation s:

    95% confidence interval of the mean = R̄ ± t(0.975, n − 1) · s / √n
    bias = R̄ − 100

The bias is reported as significant when the interval does not include 100. A result is outside the acceptance window when it is below the lower or above the upper limit given on the command line (80% and 120% unless changed).

## Distributions

Student's t is computed from the regularized incomplete beta function; quantiles are found by bisection. The test suite compares the results with printed tables.
