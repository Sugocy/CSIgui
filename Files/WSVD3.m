function [spec, Q, W, A, scaleMatrix] = WSVD3(spec, noiseCov, method, refChan)
% Whitened singular value decomposition to calculate weights and combine
% multiple coil channels in MR-data. 
%
% Compatible with a single multi-channel spectrum, requires loops or  
% cellfun to apply it to a volume. 
%
% This algorithm is based on the WSVD algorithm described in:
% Rodgers et al., http://dx.doi.org/10.1002/mrm.22230
%
% Input: 
%           spec     = [ nSamples  x nChannels ] x 1!
%           noiseCov = [ nChannels x nChannels ] x 1!
%                      or set to Nan to calculate it using the data itself
%                      and still set the whitening method. If the noise
%                      covariance matrix is calculated using the data 
%                      itself, spectra are expected, not FID. A noise
%                      vector is created using 1/8 of both tails of the 
%                      spectrum, totaling 25% of the #samples.
%           method   = Whitening (1, default), Cholesky (2), ZCA (3)
%                      None (0, no whitening). 
%                      If method equals (5), it assumes the scaleMatrix is 
%                      given but data has not been decorrelated. 
%                      The noiseCov variable is still required @ (0, none):
%                           If ZCA;         expect scaleMatrix,
%                           If Cholesky;    expect noiseCov.
%           refChan  = reference channel for scaling. First channel is the
%                      default if not present.
%                      
% Output:
%           spec = combined spectra
%           Q    = quality of svd
%           W    = weights per channel
%           A    = amplitudes per channel
%           scaleMatrix = calculated scale matrix, which can be used to
%           combine a separate noise-data-set by the same scaling using
%           wsvd combine method 5.
%
% Q. van Houtum, PhD. v12.2025
% quincyvanhoutum@gmail.com

% Parse input arguments
if nargin < 3, method = 1; end; if nargin < 4, refChan = 1; end

% calculate noise-covariance matrix using data
if nargin < 2 || sum(isnan(noiseCov(:))) == 1
    noiseCov = csi_noisecov_usingdata(spec,2);    
end

% Preperation % -------------------------------------------------------- %
nCoils = size(spec,2);
refChannel = refChan; % Used for scaling, could be any of the channels.

% Whitening % ---------------------------------------------------------- %
if method == 1 % Whitening

    if ~iscell(noiseCov), noiseCov = {noiseCov}; end
    [spec, scaleMatrix] = ...
        csi_decorrelate_noise_whitening(spec, 2, noiseCov);
    scaleMatrix = scaleMatrix{1};
    
elseif method == 0 % none
    scaleMatrix = noiseCov; % User already applied noise decorrelation.

elseif method == 2 % Cholesky
    [spec, ~, scaleMatrix] = ...
        csi_decorrelate_noise_chol(spec, 2, {noiseCov});    
    scaleMatrix = scaleMatrix{1};

elseif method == 3 % ZCA
    [spec, scaleMatrix] = csi_decorrelate_noise_zca(spec, 2, {noiseCov});    
    scaleMatrix = scaleMatrix{1};
    
elseif method == 5 % Scale matrix given, not applied yet.
    scaleMatrix = noiseCov; spec = spec * scaleMatrix;

end


% SVD % ---------------------------------------------------------------- %
[u,s,v] = svd(spec,'econ'); % svdecon() is not faster anymore...

% SVD Quality
Q = ( (s(1,1)/norm(diag(s))) * sqrt(nCoils)-1 ) / (sqrt(nCoils)-1);

% Coil amplitudes
A = v(:,1)'/scaleMatrix;

% Arbitrary scaling such that the first coil weight is real and positive
svdRescale = norm(A) * normalise(A(refChannel));

% Correct for scaling
A = A / svdRescale;

% Calculate separate weights.
if iscell(noiseCov), noiseCov = noiseCov{:}; end
W = 0.5 * (noiseCov \ A') * conj(svdRescale) * svdRescale;

% Calulate combination % ----------------------------------------------- %
spec = u(:,1) * s(1,1) * svdRescale;


function [val] = normalise(val)
val = val / norm(val); % Normalise a vector.

function noise_cov = csi_noisecov_usingdata(spec, chan_ind, noise_mask)
% Returns a noise covariance matrix with respect to each channel for 
% every voxel using the data itself.
%
% output noise_cov = {nChan x nChan} x Spatial Dimensions ...
%
% !! If no noise_mask given - it will be calculated as 2x(1/8) of the
%                              start and end of the spectrum.

dim = size(spec);
if nargin < 3
    nS = dim(1); half_nm_size = round(nS./8);
    noise_mask = [1:half_nm_size (nS - half_nm_size + 1):nS];
end

% Index for cutting data
cut_ind = arrayfun(@(x) 1:x, dim,'UniformOutput',0);
cut_ind{1} = noise_mask;
noise_data = spec(cut_ind{:});

% Reshape channel index: {nS x nChan} x spatial dimensions...
if isempty(chan_ind), chan_ind = numel(dim)+1; end

% Cell-ify and reshape data to {nS x nChan} x nVox
[noise_data, ~, szr] = csi_combine_reshape(noise_data, chan_ind);

% Noise covariance Matrix
noise_cov = cellfun(@cov, noise_data,'UniformOutput',0);
noise_cov = cellfun(@diag, noise_cov,'UniformOutput',0);
noise_cov = cellfun(@diag, noise_cov,'UniformOutput',0);

% Reshape to {noise_cov} x Spatial Dimensions
if numel(szr) >= 3 && (numel(dim)-2 > 2)
    noise_cov = reshape(noise_cov, szr(3:end)); 
end