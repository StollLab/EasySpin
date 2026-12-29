% sf_expintegral  Integral of a decaying oscillation over the detection window
%
%   integral = sf_expintegral(z,T)
%
%   Gives the integral of exp(z*t) from t = 0 to T, which is (exp(z*T)-1)/z.
%   Used by both engines of saffron for the integration of the signal over
%   the detection window (Exp.DetIntegrate), see detectionOperator in
%   sf_engine_subspace and in sf_propagate.
%
%   Input:
%     z   exponents (1/µs), array
%     T   length of the detection window (µs)
%
%   Output:
%     integral   integrals (µs), same size as z

function integral = sf_expintegral(z,T)

integral = (exp(z*T)-1)./z;
small = abs(z*T)<1e-5;  % series expansion, avoids 0/0
integral(small) = T*(1 + z(small)*T/2);

end
