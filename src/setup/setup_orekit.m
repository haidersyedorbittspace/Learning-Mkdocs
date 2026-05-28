function setup_orekit()
%SETUP_OREKIT  Bootstrap the project: MATLAB path, Java classpath, Orekit data.
%
%   SETUP_OREKIT() must be run once per MATLAB session before any code that
%   uses Orekit. It self-locates the project root, adds all source folders
%   to the MATLAB path, loads the Orekit/Hipparchus jars onto the Java
%   classpath, and registers the orekit-data-main directory as Orekit's
%   data provider. Safe to re-run: jars already on the classpath are skipped.

    % Self-locate the project root. This file lives in src/setup/, two
    % levels below the root, so strip filename -> src/setup -> src -> root.
    rootDir = fileparts(fileparts(fileparts(mfilename('fullpath'))));

    % Put all source subfolders on the MATLAB path so functions resolve.
    addpath(genpath(fullfile(rootDir, 'src')));

    % Load Orekit + Hipparchus jars onto the Java classpath. The strcmp
    % guard keeps this idempotent: javaaddpath clears the base workspace,
    % so we must avoid re-adding jars that are already present.
    jarDir  = fullfile(rootDir, 'lib');
    jarList = dir(fullfile(jarDir, '*.jar'));
    cp = javaclasspath('-all');
    for k = 1:numel(jarList)
        thisJar = fullfile(jarDir, jarList(k).name);
        if ~any(strcmp(cp, thisJar))
            javaaddpath(thisJar);
        end
    end

    % Register the Orekit data directory. Fully-qualified Java names avoid
    % any import-timing dependency on the jars loaded just above.
    manager = org.orekit.data.DataContext ...
        .getDefault() ...
        .getDataProvidersManager();

    manager.clearProviders();

    manager.addProvider( ...
        org.orekit.data.DirectoryCrawler( ...
            java.io.File(fullfile(rootDir, 'orekit-data-main')) ...
        ) ...
    );

    fprintf('Orekit data configured successfully\n');

end