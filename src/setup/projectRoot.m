function root = projectRoot()
%PROJECTROOT  Absolute path to the project root directory.
%
%   root = PROJECTROOT() returns the project root by searching upward from
%   this file's location for the 'orekit-data-main' marker directory. Using
%   a marker (rather than a fixed number of parent steps) keeps it correct
%   even if this file is moved to a different depth in the source tree.

    root = fileparts(mfilename('fullpath'));
    while ~isfolder(fullfile(root, 'orekit-data-main'))
        parent = fileparts(root);
        if strcmp(parent, root)   % reached filesystem root without a match
            error('projectRoot:notFound', ...
                  'Could not locate project root (no orekit-data-main found).');
        end
        root = parent;
    end
end
