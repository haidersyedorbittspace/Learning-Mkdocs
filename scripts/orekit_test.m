%% Load Orekit Data

setup_orekit()

%% Initialize modules

import org.orekit.frames.*

frame = FramesFactory.getEME2000();

disp(char(frame.getName()))

%% Setup the orbit