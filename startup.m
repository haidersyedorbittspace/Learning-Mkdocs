% startup.m  Project bootstrap for the Orekit-MATLAB OD project.
%
% MATLAB runs this automatically when it starts in this folder. It can also
% be invoked manually (type `startup`) after cd-ing to the project root.
%
% It locates setup_orekit (which lives in src/setup), puts it on the path,
% and runs it. setup_orekit then completes the bootstrap: full src/ path,
% Orekit/Hipparchus jars on the Java classpath, and the Orekit data provider.

rootDir = fileparts(mfilename('fullpath'));   % this file sits at the project root
addpath(fullfile(rootDir, 'src', 'setup'));   % make setup_orekit findable
setup_orekit;
