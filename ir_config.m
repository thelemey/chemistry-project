function cfg = ir_config()
root = fileparts(mfilename('fullpath'));
referenceDir = fullfile(root, 'references');

%% Файлы экспериментов
cfg.initialDir = pwd;    % начальная папка диалога, например 'D:\FTIR\experiments'
cfg.opusReader = fullfile(root, 'io', 'read_opus.py');

%% Оптимизация и шкала X
% Методы esfit: simplex, levmar, lsqnonlin, montecarlo, genetic, grid, swarm.
% Для lsqnonlin нужен Optimization Toolbox.
cfg.esfitMethod.gas = 'simplex';
cfg.esfitMethod.ice = 'levmar';
cfg.axisMode = 'linear';  % 'linear' или 'shifts' для атмосферных примесей

% Строка параметра: [старт, минимум, максимум, малый шаг, крупный шаг].
% linear: x = (1 + stretch) * x_ref + offset. Сдвиги и FWHM заданы в см⁻¹.
% shifts: x = x_ref + сдвиг окна. Строки shifts и опорные точки pivots
% следуют порядку строк Fit. Для общего диапазона сдвигов достаточно одной строки.

%% Атмосферная вода
cfg.waterRef = fullfile(referenceDir, 'H2O_25T.TXT');
cfg.waterFit = [1400 2000; 3500 4000];
cfg.waterApply = [1050 2250; 3000 4200];
cfg.water.amplitude = [1 -300 300 0.05 2.5];
cfg.water.fwhm      = [1.25 1.1 1.4 0.001 0.01];
cfg.water.stretch = [0 -2e-4 2e-4 2.5e-6 2.5e-5];
cfg.water.offset  = [0 -0.5 0.5 0.005 0.25];
cfg.water.pivots = [1590 3770 450]; % 450 для третьего окна при его добавлении
cfg.water.shifts = [0 -1 1 0.005 0.25;
                    0 -1 1 0.005 0.25;
                    0 -1 1 0.005 0.25];

%% Атмосферный метан
cfg.methaneRef = fullfile(referenceDir, 'CH4_25T.TXT');
cfg.methaneFit = [1200 1450; 2800 3200];
cfg.methaneApply = [1000 1800; 2200 3600];
cfg.methane.amplitude = [1 -300 300 0.05 2.5];
cfg.methane.fwhm      = [1.25 1.1 1.4 0.001 0.01];
cfg.methane.stretch = [0 -2e-4 2e-4 2.5e-6 2.5e-5];
cfg.methane.offset  = [0 -0.5 0.5 0.005 0.25];
cfg.methane.pivots = [1306 3017];
cfg.methane.shifts = [0 -1 1 0.005 0.25;
                      0 -1 1 0.005 0.25];

%% Атмосферный CO₂ (подгонка только по кнопке)
cfg.co2Ref = fullfile(referenceDir, 'CO2_25T.txt');
cfg.co2Fit = [600 700; 2200 2500];
cfg.co2Apply = [600 700; 2200 2500; 3500 3800];
cfg.co2.amplitude = [0 -300 300 0.05 2.5]; % при нуле вклад выключен
cfg.co2.fwhm      = [1.25 1.1 1.4 0.001 0.01];
cfg.co2.stretch = [0 -2e-4 2e-4 2.5e-6 2.5e-5];
cfg.co2.offset  = [0 -0.5 0.5 0.005 0.25];
cfg.co2.pivots = [668 2340];
cfg.co2.shifts = [0 -1 1 0.005 0.25;
                  0 -1 1 0.005 0.25];

%% Лёд
cfg.iceRefs = {fullfile(referenceDir, 'Cryostat_ice.txt'), ...
               fullfile(referenceDir, 'Detector_ice.txt')};
cfg.iceFit = [2900 3800];
cfg.ice.cryostat = [1 0 2 0.005 0.05];
cfg.ice.detector = [1 0 2 0.005 0.05];
cfg.iceCubicBaseline = true;

%% Поиск дополнительных пиков
cfg.peaks.ratio = 5;        % минимальное отношение нормированных выступания и FWHM
cfg.peaks.minSNR = 5;       % минимальное выступание в уровнях шума
cfg.peaks.heightUnit = [];  % [] = уровень шума; можно задать единицу поглощения
cfg.peaks.widthUnit = 1;    % единица ширины, см⁻¹
cfg.peaks.sigmaWindow = 5;  % полуширина маски с каждой стороны вершины, в σ

%% Базовая линия LASLS_CL для газов
cfg.baseline.p = 0.5;
cfg.baseline.lambda = 1e5;
cfg.baseline.peakP = 0.001;
cfg.baseline.peakLambda = 1e7;

%% Масштабы отображения по Y, в процентах от размаха
cfg.residualOffsetPercent = 20;
cfg.yLimitPercent = 150;            % от нуля до каждой границы рабочего окна
cfg.fullSpectrumOffsetPercent = 5;

%% Цвета графиков, RGB от 0 до 1
cfg.colors.measured = [0 0 1];
cfg.colors.model = [1 0 0];
cfg.colors.residual = [0 0.45 0];
cfg.colors.masked = [0 0 0];
cfg.colors.fullOriginal = [0 0 1];
cfg.colors.fullResult = [1 0 0];
end
