function setup
%SETUP Adds the functions of this repository to the MATLAB path.
    root = fileparts(mfilename('fullpath'));
    addpath(genpath(fullfile(root, 'src')));
end
