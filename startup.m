%STARTUP Adds the utility functions to the MATLAB path.
%   MATLAB runs this file automatically when it starts in this folder.
%   If you open scripts without starting MATLAB here, run it once manually.

addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'utils')));
