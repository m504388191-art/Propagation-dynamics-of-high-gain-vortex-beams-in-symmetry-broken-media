%% 基于公式(13)的拉盖尔-高斯光束传输仿真
clear; clc; close all;

%% 物理参数设置
w0 = 1;                    % 基准束腰半径 [单位：1]
L = 1;                     % 介质长度 [单位：1]
lambda = 632.8e-6*w0;      % 波长 [单位：w0]
z = 0.*L;                  % 传输距离 [单位：L]

w0_p = 1*w0;               % 探测场Ω_p的束腰半径
w0_c = 1*w0;               % 控制场Ω_c的束腰半径

l_p = 3;                   % 探测场Ω_p的拓扑荷数
p_p = 0;                   % 探测场Ω_p的径向指数

l_c = 2;                   % 控制场Ω_c的拓扑荷数
p_c = 0;                   % 控制场Ω_c的径向指数

% 原子系统参数 
Gamma_3 = 1;               % Γ_3 [单位：1]
Gamma_21 = 1*Gamma_3;      % Γ_21 [单位：Gamma_3]
alpha = 100;               % 吸收系数
Delta_p = 0*Gamma_3;       % 失谐量 [单位：Gamma_3]
Omega_p0 = 0.1*Gamma_3;    % 探测场Ω_p强度 [单位：Gamma_3]
Omega_c0 = 10*Gamma_3;     % 控制场Ω_c强度 [单位：Gamma_3]

%% 计算区域设置
N = 512;                   % 空间采样点数
R = 2 * max([w0_p, w0_c]); % 计算范围半径为最大束腰的三倍 [单位：w0]
x = linspace(-R, R, N);
y = linspace(-R, R, N);
[xx, yy] = meshgrid(x, y);
r = sqrt(xx.^2 + yy.^2);   % 极坐标半径
phi = atan2(yy, xx);       % 极坐标角度

%% 生成输入光场
% 生成Ω_p（拉盖尔-高斯光束）
Omega_p = generateLG(r, phi, w0_p, l_p, p_p) * Omega_p0;

% 生成Ω_c（拉盖尔-高斯光束）
Omega_c = generateLG(r, phi, w0_c, l_c, p_c) * Omega_c0;

%% 根据公式(13)计算Ω_s
% 计算中间变量A、B、C（根据图片中的定义）
A = 2 * (Gamma_21 - 2i*Delta_p) .* (Gamma_3 - 2i*Delta_p) + 8 * abs(Omega_c).^2;
B = sqrt((-3*Gamma_21*Gamma_3 + 2i*Gamma_3*Delta_p + 4i*Gamma_21*Delta_p.^2) + 32*Gamma_21*Gamma_3*abs(Omega_c).^2);
C = 3*Gamma_21*Gamma_3 - 2i*Gamma_3*Delta_p - 4i*Gamma_21*Delta_p;

% 计算分子部分
numerator_exp = -z.*alpha.*(2i*Gamma_3*Delta_p + Gamma_21.*(Gamma_3 - 4i*Delta_p))./(2*L.*A);
numerator_part1 = 4 * Omega_p .* Omega_c * Gamma_3 .* exp(numerator_exp);
numerator_part2 = exp((2*L - z).*alpha.*B./(2*L.*A)) - exp(z.*alpha.*B./(2*L.*A));
numerator = numerator_part1 .* numerator_part2;

% 计算分母部分
denominator = 1i * ((-1 + exp(alpha.*B./A)) .* C + (1 + exp(alpha.*B./A)) .* B);

% 完整表达式计算（根据公式(13)）
Omega_s = numerator ./ denominator;

%% 结果可视化（修改后版本）
% 强度归一化处理
intensity =abs(Omega_s).^2;
intensity(intensity > 6.5e-4) = 0.;  % 去除计算的噪点
% intensity = intensity / max(intensity(:));  % 归一化到[0,1]

% 相位调整到0-2π范围
phase = angle(Omega_s);
phase = mod(phase + 2*pi, 2*pi);  % 确保相位在[0, 2π)

%% 系统响应输出（优化显示版本） 
% 设置图形参数
figWidth = 10;   % 图形宽度（厘米）
figHeight = 8;   % 图形高度（厘米）
fontSize = 12;   % 字体大小（磅）
lineWidth = 1.5; % 线宽

% 强度分布
figure('Name','Ω_s Intensity', 'Units','centimeters', 'Position',[5 5 figWidth figHeight]);
imagesc(x, y, intensity);
axis equal tight; 
axis xy;
colormap hot; 
hcb = colorbar;
title('Intensity of Ω_s', 'FontSize', fontSize);
xlabel('x/w_0', 'FontSize', fontSize); 
ylabel('y/w_0', 'FontSize', fontSize);
set(gca, 'FontSize', fontSize, 'LineWidth', lineWidth);
set(hcb, 'FontSize', fontSize);

% 保存强度图（1000 DPI）
exportgraphics(gcf, 'Intensity_1000dpi.png', 'Resolution', 1000, 'BackgroundColor', 'white');

% 相位分布
figure('Name','Ω_s Phase', 'Units','centimeters', 'Position',[5 5 figWidth figHeight]);
imagesc(x, y, phase);
axis equal tight; 
axis xy;
colormap hsv; 
hcb = colorbar;
ticks = [0 pi 2*pi];
tickLabels = {'0', '\pi', '2\pi'};
set(hcb, 'Ticks', ticks, 'TickLabels', tickLabels, 'FontSize', fontSize);
title('Phase of Ω_s', 'FontSize', fontSize);
set(gca, 'FontSize', fontSize, 'LineWidth', lineWidth, 'CLim', [0 2*pi]);
xlabel('x/w_0', 'FontSize', fontSize); 
ylabel('y/w_0', 'FontSize', fontSize);

% 保存相位图（1000 DPI）
exportgraphics(gcf, 'Phase_1000dpi.png', 'Resolution', 1000, 'BackgroundColor', 'white');

%% LG光束生成函数（保持不变）
function LG = generateLG(r, phi, w0, l, p)
    X = 2*r.^2/w0^2;
    L_pl = zeros(size(X));
    for m = 0:p
        L_pl = L_pl + (-1)^m * factorial(p+abs(l)) / ...
            (factorial(m)*factorial(p-m)*factorial(abs(l)+m)) * X.^m;
    end
    norm_factor = sqrt(2*factorial(p)/(pi*factorial(p+abs(l)))/w0^2);
    LG = norm_factor .* (sqrt(2)*r/w0).^abs(l) .* exp(-r.^2/w0^2) .* L_pl .* exp(1i*l*phi);
end