function setup_orekit()

    import org.orekit.data.*
    import java.io.*

    rootDir = fileparts(mfilename('fullpath'));

    manager = DataContext ...
        .getDefault() ...
        .getDataProvidersManager();

    manager.clearProviders();

    manager.addProvider( ...
        DirectoryCrawler( ...
            File(fullfile(rootDir, 'orekit-data-main')) ...
        ) ...
    );

    fprintf('Orekit data configured successfully\n');

end