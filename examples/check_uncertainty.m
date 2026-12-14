clc; clearvars;
addpath(genpath("proc_functions"));

repo_dir = "C:\Users\tely1\PhD\";
model_dir = fullfile(repo_dir,'signal_analysis');
%%
data_path = "C:\Users\tely1\PhD\data"; %[control:filebrowser:467f]{"position":[13,38]}
data_dir = dir(fullfile(data_path,"te_dial/o3/*.mat"));

filedates = parse_ccny_filename(string({data_dir.name}));
filedates_str = string(filedates);
%%
date = filedates_str(65); %[control:dropdown:8639]{"position":[8,25]}

file_idx = find(filedates_str == date,1);
data  = load(fullfile(data_dir(file_idx).folder,data_dir(file_idx).name));

fd = 270;                           % inverse dead time (MHz)
tau_d = 1 / (fd * 1e6);             % dead-time in seconds

v = 1; % a test value
R = data.pc_R_sum ./ v; % raw total photon counts per bin
P = data.pc_P_sum ./ v; % corrected total photon counts per bin

L = 12000/v; % total number of laser shots
T = 40e6; % sampling rate

dz = 3.75;
z = data.z;
z_km = z .* 1e-3;

uTau_rel = 0.01;
uTau = uTau_rel * tau_d;

[n_bin,n_prof,~] = size(P);

P_on  = P(:,:,1);
P_off = P(:,:,2);
R_on  = R(:,:,1);
R_off = R(:,:,2);

filters = load("./aux_input_data/sg_filters.mat");

BDM = load(fullfile(model_dir,'cross_sections','ozone','bdm','bdm_287_299.mat'));
sigma_o3_on  = BDM.BDM_c287(1) .* 1e-4;
sigma_o3_off = BDM.BDM_c299(1) .* 1e-4;
dsigma_o3 = repmat(sigma_o3_on - sigma_o3_off,n_bin,n_prof);
%%
id = 5; %[control:slider:368f]{"position":[6,7]}

figure;
semilogy(z_km, squeeze(R(:,id,:)))
xlim([0 10])
ylim([1e2 1e5])
title("Raw")
xlabel("Altitude (km)")
ylabel("Total Photon Counts")
legend(["on fr" "off fr" "on nr" " off nr"])
grid on

figure;
semilogy(z_km, squeeze(P(:,id,:)))
xlim([0 10])
ylim([1e0 1e6])
title("Corrected")
xlabel("Altitude (km)")
ylabel("Total Photon Counts")
legend(["on fr" "off fr" "on nr" " off nr"])
grid on

figure;
semilogy(z_km, 1e-6 .* squeeze(P(:,id,:)) .* T ./ L)
xlim([0 10])
ylim([1e-2 2e3])
title("Corrected Counting Rate")
xlabel("Altitude (km)")
ylabel("Photon Counting Rate (MHz)")
legend(["on fr" "off fr" "on nr" " off nr"])
grid on
%%
c = filters.sg_diff(5);
c_full = repmat(c,n_bin,1);

% Uncertainty in photon counts due to detection noise
uP_DET_on  = uP_DET(P_on,  R_on);
uP_DET_off = uP_DET(P_off, R_off);

% Uncertainty in ozone number density due to detection noise
uNO3_DET = uNO3_P_X_NC(P_on, P_off, uP_DET_on, uP_DET_off, dsigma_o3, dz, c_full, 'independent');

% Uncertainty in photon counts due to saturation/dead-time correction
uP_SAT_on  = uP_SAT(P_on,  dz, L, uTau);
uP_SAT_off = uP_SAT(P_off, dz, L, uTau);

% Uncertainty in ozone number density due to saturation/dead-time correction
uNO3_SAT = uNO3_P_X_NC(P_on, P_off, uP_SAT_on, uP_SAT_off, dsigma_o3, dz, c_full, 'independent');
%%
figure;
semilogy(z_km,uP_DET_on(:,id), 'DisplayName','Detection on')
hold on
plot(z_km,uP_DET_off(:,id), 'DisplayName','Detection off')
plot(z_km,uP_SAT_on(:,id), 'DisplayName','Saturation on')
plot(z_km,uP_SAT_off(:,id), 'DisplayName','Saturation off')
hold off
xlim([0 10])
ylim([1e0 1e5])
title("Uncertainty in Photon Counts")
xlabel("Altitude (km)")
ylabel("Photon Counts")
legend(Location="best")
grid on

figure;
semilogy(z_km, uNO3_DET(:,id),"DisplayName","Detection Noise")
hold on
semilogy(z_km, uNO3_SAT(:,id),"DisplayName","Saturation Correction")
hold off
% xlim([0 10])
title("Uncertainty in Ozone Number Density")
xlabel("Altitude (km)")
ylabel("Ozone Number Density")
grid on

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline","rightPanelPercent":26.4}
%---
%[control:filebrowser:467f]
%   data: {"browserType":"Folder","defaultValue":"\"\"","label":"","run":"Nothing"}
%---
%[control:dropdown:8639]
%   data: {"defaultValue":"filedates_str(1)","itemLabels":["30-Mar-2023","03-Apr-2023","01-Jun-2023","02-Jun-2023","06-Jun-2023","07-Jun-2023","08-Jun-2023","09-Jun-2023","29-Jun-2023","30-Jun-2023","05-Jul-2023","06-Jul-2023","11-Jul-2023","12-Jul-2023","13-Jul-2023","17-Jul-2023","18-Jul-2023","19-Jul-2023","20-Jul-2023","24-Jul-2023","26-Jul-2023","27-Jul-2023","28-Jul-2023","02-Aug-2023","03-Aug-2023","05-Aug-2023","09-Aug-2023","11-Aug-2023","14-Aug-2023","16-Aug-2023","21-Aug-2023","22-Aug-2023","23-Aug-2023","31-Aug-2023","01-Sep-2023","05-Sep-2023","06-Sep-2023","07-Sep-2023","14-Sep-2023","19-Sep-2023","20-Sep-2023","21-Sep-2023","02-Oct-2023","08-Apr-2024","22-May-2024","24-May-2024","14-Jun-2024","08-Jul-2024","09-Jul-2024","11-Jul-2024","15-Jul-2024","16-Jul-2024","19-Jul-2024","26-Jul-2024","01-Aug-2024","05-Aug-2024","14-Aug-2024","15-Aug-2024","16-Aug-2024","27-Aug-2024","28-Aug-2024","05-Sep-2024","12-Sep-2024","13-Sep-2024","31-Oct-2024","07-Nov-2024","15-Nov-2024","24-Apr-2025","29-Apr-2025","20-May-2025","03-Jun-2025","12-Jun-2025","23-Jun-2025","24-Jun-2025","03-Jul-2025","08-Jul-2025","21-Jul-2025","24-Jul-2025","25-Jul-2025","28-Jul-2025","29-Jul-2025","30-Jul-2025","04-Aug-2025","05-Aug-2025","11-Aug-2025","12-Aug-2025","15-Aug-2025","26-Aug-2025","27-Aug-2025","09-Sep-2025","11-Sep-2025","12-Sep-2025","15-Sep-2025","19-Sep-2025","26-Sep-2025","06-Oct-2025","07-Oct-2025","10-Oct-2025","17-Oct-2025","21-Oct-2025","22-Oct-2025","24-Oct-2025","27-Oct-2025","24-Nov-2025","01-Dec-2025","03-Dec-2025","23-Apr-2026","24-Apr-2026","27-Apr-2026","01-May-2026","04-May-2026","05-May-2026","12-May-2026","18-May-2026","19-May-2026","20-May-2026","29-May-2026","02-Jun-2026","08-Jun-2026","09-Jun-2026","12-Jun-2026","24-Jun-2026","25-Jun-2026","29-Jun-2026","30-Jun-2026","01-Jul-2026","02-Jul-2026","03-Jul-2026","16-Jul-2026","23-Jul-2026","24-Jul-2026","25-Jul-2026","27-Jul-2026","31-Jul-2026","04-Aug-2026","07-Aug-2026","10-Aug-2026","12-Aug-2026","26-Aug-2026","04-Sep-2026","08-Sep-2026","14-Sep-2026","15-Sep-2026","21-Sep-2026","02-Oct-2026","06-Oct-2026","07-Oct-2026","08-Oct-2026","15-Oct-2026","20-Oct-2026","29-Oct-2026","30-Oct-2026","04-Nov-2026","10-Nov-2026","18-Nov-2026","19-Nov-2026","20-Nov-2026","24-Nov-2026"],"items":["filedates_str(1)","filedates_str(2)","filedates_str(3)","filedates_str(4)","filedates_str(5)","filedates_str(6)","filedates_str(7)","filedates_str(8)","filedates_str(9)","filedates_str(10)","filedates_str(11)","filedates_str(12)","filedates_str(13)","filedates_str(14)","filedates_str(15)","filedates_str(16)","filedates_str(17)","filedates_str(18)","filedates_str(19)","filedates_str(20)","filedates_str(21)","filedates_str(22)","filedates_str(23)","filedates_str(24)","filedates_str(25)","filedates_str(26)","filedates_str(27)","filedates_str(28)","filedates_str(29)","filedates_str(30)","filedates_str(31)","filedates_str(32)","filedates_str(33)","filedates_str(34)","filedates_str(35)","filedates_str(36)","filedates_str(37)","filedates_str(38)","filedates_str(39)","filedates_str(40)","filedates_str(41)","filedates_str(42)","filedates_str(43)","filedates_str(44)","filedates_str(45)","filedates_str(46)","filedates_str(47)","filedates_str(48)","filedates_str(49)","filedates_str(50)","filedates_str(51)","filedates_str(52)","filedates_str(53)","filedates_str(54)","filedates_str(55)","filedates_str(56)","filedates_str(57)","filedates_str(58)","filedates_str(59)","filedates_str(60)","filedates_str(61)","filedates_str(62)","filedates_str(63)","filedates_str(64)","filedates_str(65)","filedates_str(66)","filedates_str(67)","filedates_str(68)","filedates_str(69)","filedates_str(70)","filedates_str(71)","filedates_str(72)","filedates_str(73)","filedates_str(74)","filedates_str(75)","filedates_str(76)","filedates_str(77)","filedates_str(78)","filedates_str(79)","filedates_str(80)","filedates_str(81)","filedates_str(82)","filedates_str(83)","filedates_str(84)","filedates_str(85)","filedates_str(86)","filedates_str(87)","filedates_str(88)","filedates_str(89)","filedates_str(90)","filedates_str(91)","filedates_str(92)","filedates_str(93)","filedates_str(94)","filedates_str(95)","filedates_str(96)","filedates_str(97)","filedates_str(98)","filedates_str(99)","filedates_str(100)","filedates_str(101)","filedates_str(102)","filedates_str(103)","filedates_str(104)","filedates_str(105)","filedates_str(106)","filedates_str(107)","filedates_str(108)","filedates_str(109)","filedates_str(110)","filedates_str(111)","filedates_str(112)","filedates_str(113)","filedates_str(114)","filedates_str(115)","filedates_str(116)","filedates_str(117)","filedates_str(118)","filedates_str(119)","filedates_str(120)","filedates_str(121)","filedates_str(122)","filedates_str(123)","filedates_str(124)","filedates_str(125)","filedates_str(126)","filedates_str(127)","filedates_str(128)","filedates_str(129)","filedates_str(130)","filedates_str(131)","filedates_str(132)","filedates_str(133)","filedates_str(134)","filedates_str(135)","filedates_str(136)","filedates_str(137)","filedates_str(138)","filedates_str(139)","filedates_str(140)","filedates_str(141)","filedates_str(142)","filedates_str(143)","filedates_str(144)","filedates_str(145)","filedates_str(146)","filedates_str(147)","filedates_str(148)","filedates_str(149)","filedates_str(150)","filedates_str(151)","filedates_str(152)","filedates_str(153)","filedates_str(154)","filedates_str(155)","filedates_str(156)","filedates_str(157)","filedates_str(158)"],"itemsVariable":"filedates_str","label":"date","run":"SectionToEnd"}
%---
%[control:slider:368f]
%   data: {"defaultValue":1,"label":"id","max":104,"maxLinkedVariable":"n_prof","min":1,"run":"Section","runOn":"ValueChanged","step":1}
%---
