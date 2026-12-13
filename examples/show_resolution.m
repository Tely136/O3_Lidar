clc; clearvars;
%%
dz = 3.75;

sg = load('./aux_input_data/sg_filters.mat');
sg_diff = sg.sg_diff;

N = 1:length(sg_diff)';
M = (N*2)+1;

fc = resolution_FC(sg_diff,dz);
ir = resolution_IR(sg_diff,dz);
%%
figure;
plot(fc,M,'DisplayName','FC')
hold on
plot(ir,M,'DisplayName','IR')
hold off
ylabel('Filter Width')
xlabel('Resolution (m)')
grid on
legend

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright"}
%---
