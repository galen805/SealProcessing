function S_smooth = gaussSmooth2_nansep(S_10day_clim, sigma_t, sigma_z)
% gaussSmooth2_nansep  NaN-aware separable Gaussian smoothing for (time, z)
%
%   S_smooth = gaussSmooth2_nansep(S_10day_clim, sigma_t, sigma_z)
%
% Inputs
%   S_10day_clim  2D array (time, z) with NaNs
%   sigma_t       Gaussian sigma along time (index units)
%   sigma_z       Gaussian sigma along z (index units)
%
% Output
%   S_smooth      Smoothed array preserving edges and ignoring NaNs

S = S_10day_clim;

if ~ismatrix(S)
    error('Input must be a 2D array.');
end

if ~(isscalar(sigma_t) && isscalar(sigma_z)) || sigma_t < 0 || sigma_z < 0
    error('sigma_t and sigma_z must be nonnegative scalars.');
end

% --- remove fully-NaN rows (blank times) ---
row_good = ~all(isnan(S), 2);
S_work = S(row_good, :);

S_smooth = S_work;

% --- time smoothing ---
if sigma_t > 0
    nt = ceil(4*sigma_t);
    xt = -nt:nt;
    gt = exp(-(xt.^2)/(2*sigma_t^2));
    gt = gt / sum(gt);

    W = ~isnan(S_smooth);
    X = S_smooth;
    X(~W) = 0;

    num = conv2(X, gt(:), 'same');
    den = conv2(W, gt(:), 'same');

    S_smooth = num ./ den;
    S_smooth(den == 0) = NaN;
end

% --- vertical smoothing ---
if sigma_z > 0
    nz = ceil(4*sigma_z);
    xz = -nz:nz;
    gz = exp(-(xz.^2)/(2*sigma_z^2));
    gz = gz / sum(gz);

    W = ~isnan(S_smooth);
    X = S_smooth;
    X(~W) = 0;

    num = conv2(X, gz, 'same');
    den = conv2(W, gz, 'same');

    S_smooth = num ./ den;
    S_smooth(den == 0) = NaN;
end

% --- reinsert into original array ---
S_out = NaN(size(S));
S_out(row_good, :) = S_smooth;
S_smooth = S_out;

end
