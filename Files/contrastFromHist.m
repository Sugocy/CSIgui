function cval = contrastFromHist(data, perc, nbins)
% cval = contrastFromHist(data, %-included #pixels, #bins) 
%
% Returns the upper contrast value of "data" using the cumulative sum of 
% all histogram bins until "perc" percentage of all data samples is 
% included. This allows excluding outliers from data visualiation contrast
% limits.
% 
% Number of bins ("nbins", default = 256) and the percentage
% ("perc", default = 95) can be ommited.
%
% Quincy van Houtum, v202412
% quincyvanhoutum@gmail.com

if nargin < 2, perc = 95; end
if nargin < 3, nbins = 256; end

% Get binned data
[bin_N, bin_edges] = histcounts(data(:), nbins);
% Cummalitive sum boolean which includes "perc"-% of all data samples
% "bins" is used to exclude nan-values.
bool = cumsum(bin_N) >= ((perc./100) .* numel(data(~isnan(data))));
% First maximum where boolean is true - is the upper contrast value.
cval = bin_edges(find(bool,1, 'first'));
