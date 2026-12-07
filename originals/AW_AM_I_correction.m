% clear, clc
clc
clearvars -except standard_path Refs I_Refs;
%% Pieces------------------------------------------------------------------
function ExpRanges=Pieces(Exp, Ranges)
ExpRanges=repmat(zeros(0,2), size(Ranges,1),numel(Exp));

for ii=1:size(Ranges,1)
    mask= (Exp.Wavenumber >= Ranges(ii,1)) & (Exp.Wavenumber <= Ranges(ii,2));
    buff_W=flip(Exp.Wavenumber(mask));
    buff_A=flip(Exp.Absorbance(mask));
    linbl=linspace(buff_A(1), buff_A(end), numel(buff_A));
    linbl=linbl';
    buff_A=buff_A-linbl;
    ExpRanges{ii,1}=[buff_W, buff_A];
end
end
%% Glue together-----------------------------------------------------------
function data_new=Gluetogether(ExpRanges)
W=[];
A=[];
mm=size(ExpRanges, 1);
for kk=1:mm
    Wexp=ExpRanges{kk,1}(:,1);
    % Aexp=ExpRanges{k}(:,2)*StatCoeff(k);
    Aexp=ExpRanges{kk,1}(:,2);
    W=[W;Wexp];
    A=[A;Aexp];
end
data_new=[W, A];
end
%% Non-trivial masking function -------------------------------------------
function mask=maskpeaks(y, halfWidth)
% baseline fitting
intervals = [1 numel(y)];
pVals = 0.05;
lambdasAsym = 1e3;
lambdaWhit = 100;
mu = 0;
maxIter = 50;
tol = 1e-6;

[baseline, ~] = LASLS_CL(y, intervals, pVals, lambdasAsym, lambdaWhit, mu, maxIter, tol);
y=y-baseline;

% sgl smoothing
order = 3;
framelen = 2*ceil(halfWidth/2)+1;
y= sgolayfilt(y,order,framelen);


% Find peaks: set prominence threshold based on noise level
minProm = 3 * std(y(y < median(y) + 3*std(y))); % Roughly estimate noise level
[~, locs] = findpeaks(y, 'MinPeakProminence', minProm);

% Generate mask: take points within a certain distance to the left and right of each peak position
mask = true(size(y));
for k = 1:numel(locs)
    idx = max(1, locs(k)-halfWidth) : min(numel(y), locs(k)+halfWidth);
    mask(idx) = false;
end
end

%% Convolution function----------------------------------------------------
function [W_conv, A_conv] = gauss_conv_fit(Ref_data, Par)
% Ref_data=Ref.Ref_data;
% X-axis increment (must be uniform)
W_ref=Ref_data(:,1);
A_ref=Ref_data(:,2);
dx = abs((W_ref(1) - W_ref(end))/numel(W_ref));

% Convert physical FWHM to sigma in "number of points"
% Formula: FWHM = 2 * sqrt(2*ln(2)) * sigma ≈ 2.355 * sigma
sigma_pts = (Par.fwhm_target / dx) / (2 * sqrt(2 * log(2)));


% Determine kernel half-width (at least 3-4 sigma)
half_width = ceil(4 * sigma_pts); 
kernel_x = -half_width : half_width;

% Generate Gaussian kernel and normalize (ensure sum is 1 to maintain spectral intensity)
gauss_kernel = exp(-(kernel_x.^2) / (2 * sigma_pts^2));
gauss_kernel = gauss_kernel / sum(gauss_kernel);

% Perform convolution and keep the same length as the original spectrum
W_conv =W_ref;
A_conv =conv(A_ref, gauss_kernel, 'same');
end

%% Atmospheric contaminants fitting function-------------------------------
function [W_new, A_new] = Atmospheric(Pars, Exp, Ref)
mm=size(Pars,1);
W_sum=[];
A_sum=[];
for j=1:mm
% [W_conv, A_conv]=gauss_conv_fit(Ref.RefRanges{j,1}, Pars{j,1});
% A_conv=A_conv*Pars{j,1}.coeff;
[W_conv, A_conv]=gauss_conv_fit(Ref.RefRanges{j,1}, Pars{1,1});
A_conv=A_conv*Pars{1,1}.coeff;
W_conv=W_conv+Pars{j,1}.dW;
W_sum=[W_sum; W_conv];
A_sum=[A_sum; A_conv];
end

W_new=Exp.Exp_data(:,1);
A_new=interp1(W_sum,A_sum, W_new,'linear','extrap');

% A_new=interp1(W_sum,A_sum, W_new,'linear',0);
end
%% Atmospheric contaminants fitting function (with baseline)---------------
function [W_new, A_new] = AtmosphericBL(Pars, Exp, Ref)
intervals = [1 numel(Exp.Exp_data(:,2))];
pVals = 0.5;
lambdasAsym = 1e5;
lambdaWhit = 100;
mu = 0;
maxIter = 50;
tol = 1e-6;
W_sum=[];
A_sum=[];
mm=size(Pars,1);
for j=1:mm
% [W_conv, A_conv]=gauss_conv_fit(Ref.RefRanges{j,1}, Pars{j,1});
% A_conv=A_conv*Pars{j,1}.coeff;
[W_conv, A_conv]=gauss_conv_fit(Ref.RefRanges{j,1}, Pars{1,1});
A_conv=A_conv*Pars{1,1}.coeff;
W_conv=W_conv+Pars{j,1}.dW;
W_sum=[W_sum; W_conv];
A_sum=[A_sum; A_conv];
end

W_new=Exp.Exp_data(:,1);

A_new=interp1(W_sum,A_sum, W_new,'linear',0);

[baseline, ~] = LASLS_CL(Exp.Exp_data(:,2)-A_new, intervals, pVals, lambdasAsym, lambdaWhit, mu, maxIter, tol);
A_new=A_new+baseline;
end

%% Atmospheric contaminants pre-fitting function---------------------------
function Pars=PreAtmFit(Exp, Ref, Ranges)
% Generate working datasets------------------------------------------------
Exp.ExpRanges=Pieces(Exp, Ranges);
Exp.Exp_data=Gluetogether(Exp.ExpRanges);
Ref.RefRanges=Pieces(Ref, Ranges);

% Initizalization of fitting parameters------------------------------------
mm=size(Ranges,1);
for j=1:mm
    Pars{j,1}=struct('coeff', 1.0, 'fwhm_target', 1.35, 'dW', 0.0);
    ParVars{j,1}=struct('coeff', 0.00, 'fwhm_target', 0.00, 'dW', 0.5);
end
ParVars{1,1}=struct('coeff', 300, 'fwhm_target', 0.00, 'dW', 0.5);

% General optimization parameters------------------------------------------
FitOpt.Verbosity = 0;
FitOpt.BaseLine = [];
FitOpt.AutoScale = 'none';
FitOpt.Method = 'simplex';
FitOpt.TolFun= 0.01;
preFitOpt=FitOpt;
preFitOpt.maxTime=0.5/60;

% Preliminary baseline fitting---------------------------------------------
intervals = [1 numel(Exp.Exp_data(:,2))];
pVals = 0.5;
lambdasAsym = 1e5;
lambdaWhit = 100;
mu = 0;
maxIter = 50;
tol = 1e-6;
[baseline, ~] = LASLS_CL(Exp.Exp_data(:,2), intervals, pVals, lambdasAsym, lambdaWhit, mu, maxIter, tol);
Exp.Exp_data(:,2)=Exp.Exp_data(:,2)-baseline;

% Preliminary fitting------------------------------------------------------
fit0=esfit(Exp.Exp_data(:,2), @AtmosphericBL, {Pars, Exp, Ref},{ParVars},preFitOpt);

Pars=fit0.argsfit{1,1};

end

%% Multireference fitting function-----------------------------------------
function [W, A] = Multiref(Pars, Refs)
A=zeros(numel(Refs(1).cW),1);
W=Refs(1).cW;
for j=1:numel(Pars)
    A=A+Pars{1,j}.c*Refs(j).cA;
end
end

%% Loading of atmospheric reference data-----------------------------------
ref_filepath="...";
ref_filenames=["H2O_25T.TXT","H2O_50T.TXT"] ;
num1=numel(ref_filenames);
for j=1:num1
    Refs(j).filepath=strcat(ref_filepath, ref_filenames(j));
    fileID = fopen(Refs(j).filepath);
    C_data = textscan(fileID,'%f %f');
    fclose(fileID);
    Refs(j).Wavenumber=C_data{1,1};
    Refs(j).Absorbance=C_data{1,2};
end


ref_filepath="...";
ref_filenames=["CH4_5T.TXT", "CH4_25T.TXT","CH4_50T.TXT"] ;
num2=numel(ref_filenames);

for j=num1+1:num1+num2
    Refs(j).filepath=strcat(ref_filepath, ref_filenames(j-num1));
    fileID = fopen(Refs(j).filepath);
    C_data = textscan(fileID,'%f %f');
    fclose(fileID);
    Refs(j).Wavenumber=C_data{1,1};
    Refs(j).Absorbance=C_data{1,2};
end
%% Loading of ice reference data-------------------------------------------
if exist('standard_path','var') == 0
    standard_path="...";
end

i_ref_filepath="...";
i_ref_filenames=["Cryostat_ice.txt","Detector_ice.txt"];

for j=1:numel(i_ref_filenames)
    I_Refs(j).filepath=strcat(i_ref_filepath, i_ref_filenames(j));
    fileID = fopen(I_Refs(j).filepath);
    C_data = textscan(fileID,'%f %f');
    fclose(fileID);
    I_Refs(j).Wavenumber=C_data{1,1};
    I_Refs(j).Absorbance=C_data{1,2};
end

%% Loading of experimental data--------------------------------------------
script_filepath="...";

[exp_filename, exp_filepath] = uigetfile({'*.0'; '*.1'; '*.2'; '*.3'; '*.txt'; '*.dpt'; '*.dat'},  'Select your data file', standard_path);
[~, namenoext, ext] = fileparts(exp_filename);
standard_path =exp_filepath;
if ~isempty(regexp(ext, '^\.\d+$', 'once'))
    Exp.filepath=strcat(exp_filepath, exp_filename);
    [X_py, Y_py] = pyrunfile(script_filepath, ["W_np" "A_np"], file_path=Exp.filepath);
    X_mat = double(X_py);
    Y_mat = double(Y_py);
    Exp.Wavenumber = X_mat(:);
    Exp.Absorbance = Y_mat(:);
else
    Exp.filepath=strcat(exp_filepath, exp_filename);
    fileID = fopen(Exp.filepath);
    C_data = textscan(fileID,'%f %f');
    fclose(fileID);
    Exp.Wavenumber=C_data{1,1};
    Exp.Absorbance=C_data{1,2};
end
% Buffer Experiment structure for running sections not in their order
Exp_buff.Wavenumber=Exp.Wavenumber;
Exp_buff.Absorbance=Exp.Absorbance;
Exp_buff.Absorbance_old=Exp.Absorbance;

%% Atmospheric water fitting-----------------------------------------------
% Generate working datasets------------------------------------------------
Ranges= [1400 2000; 3500 4000];
Ranges_final= [1050 2250; 3000 4200];
Ref=Refs(1);
Ref.RefRanges=Pieces(Ref, Ranges);
% Exp_buff.Absorbance=Exp_buff.Absorbance_old; % uncomment if you want to run the fit again with the unprocessed spectrum
Exp_buff.ExpRanges=Pieces(Exp_buff, Ranges);
Exp_buff.Exp_data=Gluetogether(Exp_buff.ExpRanges);

% General optimization parameters------------------------------------------
FitOpt1.Verbosity = 0;
FitOpt1.BaseLine = [];
FitOpt1.AutoScale = 'none';
FitOpt1.Method = 'simplex';
FitOpt1.TolFun= 0.01;
FitOpt1.Mask= true(size(Exp_buff.Exp_data(:,1)));

% Initizalization of fitting parameters------------------------------------
m=size(Ranges,1);
for j=1:m
    Pars{j,1}=struct('coeff', 1.0, 'fwhm_target', 1.35, 'dW', 0.0);
    ParVars{j,1}=struct('coeff', 0.00, 'fwhm_target', 0.00, 'dW', 0.2);
end
ParVars{1,1}=struct('coeff', 300, 'fwhm_target', 0.07, 'dW', 0.2);
% Preliminary fitting------------------------------------------------------
Pars=PreAtmFit(Exp_buff, Ref, Ranges);
[~, A_Water]=AtmosphericBL(Pars, Exp_buff, Ref);

% Baseline fitting of Exp--------------------------------------------------
A_corr=Exp_buff.Exp_data(:,2)-A_Water;

intervals = [1 numel(Exp_buff.Exp_data(:,2))];
pVals = 0.5;
lambdasAsym = 1e5;
lambdaWhit = 100;
mu = 0;
maxIter = 50;
tol = 1e-6;

[baseline, ~] = LASLS_CL(Exp_buff.Exp_data(:,2), intervals, pVals, lambdasAsym, lambdaWhit, mu, maxIter, tol);
Exp_buff.Exp_data(:,2)=Exp_buff.Exp_data(:,2)-baseline;

% Masking of peaks---------------------------------------------------------
halfWidth=20;
FitOpt1.Mask=maskpeaks(A_corr,halfWidth);

% Final fitting------------------------------------------------------------
esfit(Exp_buff.Exp_data(:,2), @AtmosphericBL, {Pars, Exp_buff, Ref},{ParVars},FitOpt1);

msgfig = msgbox('The program is waiting for the fitting parameters. After the fitting is complete, press "Save parameter set", "export" in the interactive window. Check that the parameter set is number 1. Then click OK in this dialog box','FIRST READ IT!','modal');
uiwait(msgfig)

Pars=fit1.argsfit{1,1};

Ref.RefRanges=Pieces(Ref, Ranges_final);
Exp_buff.Exp_data=[Exp_buff.Wavenumber, Exp_buff.Absorbance];
[~, Exp.A_Water]=Atmospheric(Pars, Exp_buff, Ref);

% Generation of the final dataset------------------------------------------
Exp_buff.Absorbance_old=Exp_buff.Absorbance;
Exp_buff.Absorbance=Exp_buff.Absorbance-Exp.A_Water;

%% Atmospheric methane fitting---------------------------------------------
% Generate working datasets------------------------------------------------
Ranges= [1200 1450; 2800 3200];
Ranges_final= [1000 1800; 2200 3600];
Ref=Refs(4);
Ref.RefRanges=Pieces(Ref, Ranges);
% Exp_buff.Absorbance=Exp_buff.Absorbance_old; % uncomment if you want to run the fit again with the unprocessed spectrum
Exp_buff.ExpRanges=Pieces(Exp_buff, Ranges);
Exp_buff.Exp_data=Gluetogether(Exp_buff.ExpRanges);

% General optimization parameters------------------------------------------
FitOpt2.Verbosity = 0;
FitOpt2.BaseLine = [];
FitOpt2.AutoScale = 'none';
FitOpt2.Method = 'simplex';
FitOpt2.TolFun= 0.01;
FitOpt2.Mask= true(size(Exp_buff.Exp_data(:,1)));

% Initizalization of fitting parameters------------------------------------
m=size(Ranges,1);
for j=1:m
    Pars{j,1}=struct('coeff', 1.0, 'fwhm_target', 1.35, 'dW', 0.0);
    ParVars{j,1}=struct('coeff', 0.00, 'fwhm_target', 0.00, 'dW', 0.2);
end
ParVars{1,1}=struct('coeff', 300, 'fwhm_target', 0.07, 'dW', 0.2);
% Preliminary fitting------------------------------------------------------
Pars=PreAtmFit(Exp_buff, Ref, Ranges);
[~, A_Methane]=AtmosphericBL(Pars, Exp_buff, Ref);

% Baseline fitting---------------------------------------------------------
A_corr=Exp_buff.Exp_data(:,2)-A_Methane;

intervals = [1 numel(Exp_buff.Exp_data(:,2))];
pVals = 0.5;
lambdasAsym = 1e5;
lambdaWhit = 100;
mu = 0;
maxIter = 50;
tol = 1e-6;

[baseline, ~] = LASLS_CL(Exp_buff.Exp_data(:,2), intervals, pVals, lambdasAsym, lambdaWhit, mu, maxIter, tol);
Exp_buff.Exp_data(:,2)=Exp_buff.Exp_data(:,2)-baseline;

% Masking of peaks---------------------------------------------------------
halfWidth=20;
FitOpt2.Mask=maskpeaks(A_corr,halfWidth);

% Final fitting------------------------------------------------------------
esfit(Exp_buff.Exp_data(:,2), @AtmosphericBL, {Pars, Exp_buff, Ref},{ParVars},FitOpt2);

msgfig = msgbox('The program is waiting for the fitting parameters. After the fitting is complete, press "Save parameter set", "export" in the interactive window. Check that the parameter set is number 1. Then click OK in this dialog box','FIRST READ IT!','modal');
uiwait(msgfig)

Pars=fit1.argsfit{1,1};

Ref.RefRanges=Pieces(Ref, Ranges_final);
Exp_buff.Exp_data=[Exp_buff.Wavenumber, Exp_buff.Absorbance];
[~, Exp.A_Methane]=Atmospheric(Pars, Exp_buff, Ref);

% Generation of the final dataset------------------------------------------
Exp_buff.Absorbance_old=Exp_buff.Absorbance;
Exp_buff.Absorbance=Exp_buff.Absorbance-Exp.A_Methane;

%% Ice fitting-------------------------------------------------------------
% Generate working datasets------------------------------------------------
Ranges= [2500 4000];
% Exp_buff.Absorbance=Exp_buff.Absorbance_old; % uncomment if you want to run the fit again with the unprocessed spectrum
Exp_buff.ExpRanges=Pieces(Exp_buff, Ranges);
Exp_buff.Exp_data=Gluetogether(Exp_buff.ExpRanges);


n=size(I_Refs,1);
for i=1:n
    I_Pars{1,i}=struct('c', 1.0);
    I_ParVars{1,i}=struct('c', 1.0);

    I_Refs(i).newA = interp1(I_Refs(i).Wavenumber, I_Refs(i).Absorbance, Exp_buff.Wavenumber,'linear',0);
    I_Refs(i).newW = Exp_buff.Wavenumber;
    refmask = (I_Refs(i).newW >= Ranges(1)) & (I_Refs(i).newW <= Ranges(2));
    I_Refs(i).cW = flip(I_Refs(i).newW(refmask));
    I_Refs(i).cA = flip(I_Refs(i).newA(refmask));
end

% General optimization parameters------------------------------------------
FitOpt3.Verbosity = 0;
FitOpt3.BaseLine = 3;
FitOpt3.AutoScale = 'none';
FitOpt3.Method = 'levmar';
FitOpt3.TolFun= 0.0000001;
FitOpt3.x = linspace(Exp_buff.Exp_data(1,1), Exp_buff.Exp_data(end,1), numel(Exp_buff.Exp_data(:,1)));
FitOpt3.Mask= true(size(Exp_buff.Exp_data(:,1)));

% Preliminary fitting------------------------------------------------------
fit0=esfit(Exp_buff.Exp_data(:,2), @Multiref, {I_Pars, I_Refs},{I_ParVars},FitOpt3);

I_Pars=fit0.argsfit{1,1};
[~, A_Ice]=Multiref(I_Pars, I_Refs);
% Baseline fitting---------------------------------------------------------
A_corr=Exp_buff.Exp_data(:,2)-A_Ice;

intervals = [1 numel(Exp_buff.Exp_data(:,2))];
pVals = 0.5;
lambdasAsym = 1e5;
lambdaWhit = 100;
mu = 0;
maxIter = 50;
tol = 1e-6;

[baseline, ~] = LASLS_CL(Exp_buff.Exp_data(:,2), intervals, pVals, lambdasAsym, lambdaWhit, mu, maxIter, tol);
A_corr=A_corr-baseline;

% Masking of peaks---------------------------------------------------------
halfWidth=20;
FitOpt3.Mask=maskpeaks(A_corr,halfWidth);

% Final fitting------------------------------------------------------------
esfit(Exp_buff.Exp_data(:,2), @Multiref, {I_Pars, I_Refs},{I_ParVars},FitOpt3);
msgfig = msgbox('The program is waiting for the fitting parameters. After the fitting is complete, press "Save parameter set", "export" in the interactive window. Check that the parameter set is number 1. Then click OK in this dialog box','FIRST READ IT!','modal');
uiwait(msgfig);


% Fitted combination of reference spectra---------------
Exp.A_Ice=zeros(numel(Exp.Wavenumber),1);
for i=1:n
I_Pars{1,i}.c=fit1.argsfit{1,1}{1,i}.c;
Exp.A_Ice=Exp.A_Ice+I_Refs(i).newA*I_Pars{1,i}.c;
end

% Generation of the final dataset------------------------------------------
Exp_buff.Absorbance_old=Exp_buff.Absorbance;
Exp_buff.Absorbance=Exp_buff.Absorbance-Exp.A_Ice;

%% Plot the final results--------------------------------------------------
offset=(max(Exp.Absorbance)-min(Exp.Absorbance))*0.05;
plot(Exp.Wavenumber, Exp.Absorbance, Exp_buff.Wavenumber, Exp_buff.Absorbance-offset);
% plot(Exp.Wavenumber, Exp.Absorbance, Exp.Wavenumber, Exp.A_Ice-offset);
% plot(Exp_buff.Wavenumber, Exp_buff.Absorbance_old, Exp_buff.Wavenumber, Exp_buff.Absorbance-offset);

%% Write the result as as text file----------------------------------------
fin_data=[Exp_buff.Wavenumber, Exp_buff.Absorbance];
new_exp_filename= strcat(namenoext,'_AW_AM_I_corr.txt');
quest = strcat("New file is ", new_exp_filename,".");
quest=[quest,"Do you want to save this file?"];

answer = questdlg(quest);
if (strcmp(answer,'Yes')==1)
newFilePath = fullfile(exp_filepath, new_exp_filename);

writematrix(fin_data, newFilePath, 'Delimiter', '\t');
end

