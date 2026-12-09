# Control systems — initial continuous-time SISO scope

Status: initial, bounded implementation. This is not completion of Phase 9.

## Reference review

- MIT OpenCourseWare, **2.004 Dynamics and Control II** (Spring 2008), lecture sequence: transfer functions and component models; standard inputs; poles and zeros; first- and second-order responses; closed-loop systems; Routh–Hurwitz; sinusoidal/frequency response and Bode plots. [Lecture notes index](https://ocw.mit.edu/courses/2-004-dynamics-and-control-ii-spring-2008/pages/lecture-notes/).
- MIT OpenCourseWare, **16.30 Feedback Control Systems** (Fall 2010), lecture sequence: frequency response and Bode design; state-space models; transfer-function realizations; system zeros; controllability; pole placement; digital control. [Lecture notes index](https://ocw.mit.edu/courses/16-30-feedback-control-systems-fall-2010/pages/lecture-notes/).
- MIT OpenCourseWare, **16.06 Principles of Automatic Control** (Fall 2012), lecture sequence: closed-loop response, time-domain specifications, Routh criterion, PID, root locus, frequency response and digital control. [Lecture notes index](https://ocw.mit.edu/courses/16-06-principles-of-automatic-control-fall-2012/pages/lecture-notes/).

The course outlines guide topic selection; they are not a substitute for reviewing each lecture derivation or for independent engineering review. Veritas' implementation below is original and deliberately restricted.

## Implemented model

For zero initial conditions, a continuous-time SISO transfer function is

\[
G(s)=\frac{Y(s)}{U(s)}=\frac{b_m s^m+\cdots+b_1s+b_0}
{s^n+a_{n-1}s^{n-1}+\cdots+a_1s+a_0}.
\]

Coefficients are real and supplied in descending powers of \(s\). The denominator is normalized to monic form. Only proper systems with denominator order one or two are accepted; the numerator order may not exceed the denominator order.

The controllable companion realization is \(\dot{x}=Ax+Bu\), \(y=Cx+Du\). For a first-order denominator \(s+a_0\), the realization is

\[
A=[-a_0],\quad B=[1],\quad
C=[b_0-Da_0],\quad D=b_1,
\]

where the numerator is padded to \(b_1s+b_0\). For a second-order denominator \(s^2+a_1s+a_0\),

\[
A=\begin{bmatrix}0&1\\-a_0&-a_1\end{bmatrix},\quad
B=\begin{bmatrix}0\\1\end{bmatrix},\quad
C=\begin{bmatrix}b_0-Da_0 & b_1-Da_1\end{bmatrix},\quad D=b_2,
\]

where the numerator is padded to \(b_2s^2+b_1s+b_0\). The implementation exposes this realization but does not accept arbitrary user-supplied state-space matrices yet.

## Poles, zeros and stability

Poles are the roots of the denominator; finite zeros are roots of the numerator. Closed-form real/complex roots are used only through degree two. For the monic second-order denominator, the Routh array is

\[
\begin{array}{c|cc}
s^2&1&a_0\\
s^1&a_1&0\\
s^0&a_0&
\end{array}
\]

and asymptotic stability requires \(a_1>0\) and \(a_0>0\). A first-order denominator \(s+a_0\) is stable when \(a_0>0\). Zero boundary coefficients are reported as marginal in this limited first/second-order classifier; they are not silently called stable. This is not a general higher-order Routh implementation.

A constant scalar negative-feedback path \(H\) is closed using

\[
T(s)=\frac{G(s)}{1+H G(s)}.
\]

This operation is algebraic; the resulting transfer function is revalidated for properness and supported order.

## Time and frequency response

For a unit step, the state equation is integrated from \(x(0)=0\) with \(u=1\). For a unit impulse, the regular response is integrated from \(x(0^+)=B\) with \(u=0\). If \(D\ne0\), the full impulse response also contains \(D\delta(t)\); the code reports this impulse weight separately rather than pretending it is an ordinary finite sample.

Time integration uses fixed-step classical RK4 with a maximum of 20,000 intervals. The selected step is reduced when necessary to land exactly on the requested final time. This is not an adaptive solver and provides no error estimate. Fast or unstable modes may require smaller steps; users must check refinement.

Frequency response is evaluated at \(s=j\omega\). The sweep uses positive, logarithmically spaced rad/s values and returns magnitude and phase. It does not calculate gain/phase margins or automatically identify crossover frequencies.

## API and browser use

Python example:

    from veritas.control import transfer_function, simulate_response, routh_hurwitz

    plant = transfer_function([25], [1, 4, 25])
    print(routh_hurwitz(plant))
    trace = simulate_response(plant, duration=5, step_size=0.01, kind="step")
    print(trace.time[-1], trace.output[-1])

Browser: open **Control systems — continuous-time SISO** from the laboratory home page. The JSON form accepts numerator/denominator arrays, response kind, duration, maximum step, frequency sweep limits, and an optional constant feedback gain.

## Verification and limits

Tests use independent closed-form values for a first-order exponential response and an underdamped second-order step response, known pole locations, direct-feedthrough impulse weighting, frequency response, and negative-feedback coefficient algebra. Both Python and JavaScript implementations are kept in parity.

Current scope excludes higher-order polynomials, MIMO systems, delays, arbitrary state-space input, controllability/observability, root locus, PID design, discrete-time/z-domain control, saturation, anti-windup, nonlinear plants, actuator/sensor models, noise, robust control, and hardware-in-the-loop validation. No physical experiment or external engineering review is claimed. This is an educational analytical/numerical reference, not a certified controller-design tool.
