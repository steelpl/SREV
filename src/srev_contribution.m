function C = srev_contribution(R, method)
%SREV_CONTRIBUTION Percentage contribution of each source to total SREV.
%
%   C = SREV_CONTRIBUTION(R) returns a struct with fields M, S and E
%   (percent), computed from the output R of SREV_COMPONENTS.
%
%   method
%     'variance' (default)  100 * SREV_x^2 / SREV_T^2. Consistent with
%                           Eq. (4); the three shares sum to 100.
%     'linear'              100 * SREV_x / (SREV_M + SREV_S + SREV_E).
%
%   The manuscript (Figure 5, Figure S3c) reports source contributions
%   but does not state the formula. 'variance' is the default here
%   because it follows from Eq. (4). Check against the original code
%   before reproducing the published figures (see TODO.md).
%
%   Relative SREVs share the same denominator (the mean), so the shares
%   are identical for absolute and relative SREV.

if nargin < 2 || isempty(method)
    method = 'variance';
end
switch lower(method)
    case 'variance'
        den = R.M.^2 + R.S.^2 + R.E.^2;
        C.M = 100 * R.M.^2 ./ den;
        C.S = 100 * R.S.^2 ./ den;
        C.E = 100 * R.E.^2 ./ den;
    case 'linear'
        den = R.M + R.S + R.E;
        C.M = 100 * R.M ./ den;
        C.S = 100 * R.S ./ den;
        C.E = 100 * R.E ./ den;
    otherwise
        error('srev_contribution:method', ...
            'Unknown method "%s". Use ''variance'' or ''linear''.', method);
end
C.method = lower(method);
end
