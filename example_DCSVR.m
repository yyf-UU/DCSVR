% Run DCSVR using one real, preprocessed Day 1/Day 2 motor-unit example.
% The required MATLAB helper functions are included in the helpers folder.
clear; clc;
here = fileparts(mfilename('fullpath'));
addpath(here,fullfile(here,'helpers'));
load(fullfile(here,'Common_MU_example.mat'));
part1 = load(fullfile(here,'sEMG_part1.mat'),'signal_part1');
part2 = load(fullfile(here,'sEMG_part2.mat'),'signal_part2');
pre_dayn_data_sEMG = [part1.signal_part1, part2.signal_part2];
clear part1 part2;
stored = load(fullfile(here,'Results_example.mat'),'DaynResults');
fs = 2048;
exFactor = 10;
tolerance = 0.2;

day1MU.Ctx = CommonMU.Day1ctx;
day1MU.MUPulses = {CommonMU.Day1MUST};
daynMU.MUPulsesonline = CommonMU.DaynMUST_online;
daynMU.PNRonline = CommonMU.Dayn_PNR_online;
daynMU.Covonline = CoVISI(daynMU.MUPulsesonline,fs);
% Target-day offline MUST is optional and used only for evaluation.
daynMU.MUPulses = {CommonMU.DaynMUST_refer};

eSig = extend(pre_dayn_data_sEMG,exFactor);
eSig = eSig(:,exFactor/2:end-exFactor/2);
Cxx_day2 = eSig*eSig'/size(eSig,2);
lambda_boot = 0.8*trace(Cxx_day2)/size(Cxx_day2,1);
clear eSig Cxx_day2;

Results = DCSVR_Process(day1MU,daynMU,pre_dayn_data_sEMG, ...
    day1_force,day1_MVC,dayn_force,dayn_MVC,exFactor,lambda_boot,tolerance);
disp(Results);
assert(isequal(Results.daynpulses(:),stored.DaynResults.DCSVRpulse(:)), ...
    'Tracked pulses differ from the recorded DCSVR result.');

% Verify that omitting target-day offline labels leaves tracking unchanged.
withoutReference = rmfield(daynMU,'MUPulses');
noReferenceResults = DCSVR_Process(day1MU,withoutReference,pre_dayn_data_sEMG, ...
    day1_force,day1_MVC,dayn_force,dayn_MVC,exFactor,lambda_boot,tolerance);
assert(isequal(Results.daynpulses,noReferenceResults.daynpulses));
assert(isnan(noReferenceResults.RoA) && isnan(noReferenceResults.F1));

Band = make_day1_rate_band_v2(day1MU.MUPulses{1},day1_force,day1_MVC, ...
    dayn_force,dayn_MVC,tolerance,[0 30],1);
fprintf('Tracked %d real pulses; stored result reproduced.\n',numel(Results.daynpulses));
