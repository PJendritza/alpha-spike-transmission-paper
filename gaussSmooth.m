function [ dataSmooth ] = gaussSmooth( data, Fs, sigma_ms )
%GAUSSSMOOTH Smoothes inputdata with sampling rate Fs along first dimention with a gaussian
%kernel of sigma milliseconds
%  
% Mar 2021: modified so uses smoothdata.m, P. Jendritza
% sigma_ms is the Gaussian standard deviation in milliseconds.

sigma_s = sigma_ms/1000; % one sigma in seconds

% matlab's 'smoothdata.m' always cuts the window at 2.5 sigma
gCut = 2.5; % gauss window is cut at 2.5 sigma - do not change when using 'smoothdata.m'
gWinSize = round(Fs*sigma_s*gCut*2);


dataSmooth = double(data)'; % allocate

dataSmooth = smoothdata(data','gaussian',gWinSize)'; 

end
