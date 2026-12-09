function cfg = ir_config()
% Edit these paths once before using the application with measured spectra.
root = fileparts(mfilename('fullpath'));
referenceDir = fullfile(root, 'references');
cfg.initialDir = pwd;
cfg.opusReader = fullfile(root, 'io', 'read_opus.py');
cfg.waterRef = fullfile(referenceDir, 'H2O_25T.TXT');
cfg.methaneRef = fullfile(referenceDir, 'CH4_25T.TXT');
cfg.iceRefs = {fullfile(referenceDir, 'Cryostat_ice.txt'), ...
               fullfile(referenceDir, 'Detector_ice.txt')};
cfg.waterFit = [1400 2000; 3500 4000];
cfg.waterApply = [1050 2250; 3000 4200];
% To add a third water shift, append [450 700] to both matrices.
cfg.methaneFit = [1200 1450; 2800 3200];
cfg.methaneApply = [1000 1800; 2200 3600];
cfg.iceFit = [2500 4000];
cfg.iceCubicBaseline = true;   % fit a smooth cubic background along with the two ice references
% Display only. Enter percentages: 150 means limits of -150% and +150%.
cfg.residualOffsetPercent = 20;     % fraction of each band's model span, in percent
cfg.yLimitPercent = 150;            % distance from zero to each Y limit, in percent of model span
cfg.fullSpectrumOffsetPercent = 5;  % downward offset, in percent of the original spectrum's span
cfg.peaks.ratio = 5;           % normalized peak prominence / FWHM
cfg.peaks.minSNR = 5;          % minimum prominence in units of measured noise
cfg.peaks.heightUnit = [];     % [] = measured noise, or a fixed absorbance unit
cfg.peaks.widthUnit = 1;       % wavenumber unit for the ratio, cm^-1
cfg.peaks.localP = 0.001;      % LASLS inside detected positive peaks (gas only)
cfg.peaks.localLambda = 1e7;
end
