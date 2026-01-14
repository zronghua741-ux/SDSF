% clc;clear all;close all;
% % 假设你有一个时间序列数据 y
% Fs = 1000;  % 采样频率 (Hz)
% T = 1/Fs;   % 采样周期
% L = 1000;   % 信号长度
% t = (0:L-1)*T;  % 时间向量
% 
% % 生成一个示例信号 (例如正弦波和噪声)
% f1 = 50;    % 信号频率1 (Hz)
% f2 = 150;   % 信号频率2 (Hz)
% y = 0.7*sin(2*pi*f1*t) + sin(2*pi*f2*t) + 0.5*randn(size(t));  % 复合信号 + 噪声

% 对信号进行傅里叶变换
function [P1,Y,f]=fourier(y)
 % y=x;
Y = fft(y);
Fs=1;
L=length(y);

% 计算频率轴
P2 = abs(Y/L);  % 双边频谱
P1 = P2(1:L/2+1);  % 单边频谱（取前半部分）
P1(2:end-1) = 2*P1(2:end-1);  % 由于对称性，除了第一个和最后一个点外需要乘以2

f = Fs*(0:(L/2))/L;  % 频率向量

%绘制频谱
% figure;
% plot(f, P1);
% title('单边频谱');
% xlabel('频率 (Hz)');
% ylabel('|P1(f)|');
% grid on;




















% Y1=Y;
% Y1(find(f>0.032))=0;
% 
% % X1=f(1:length(Y1));
% % plot(X1,Y1)
% % Perform Inverse Fourier Transform
% filtered_time_series = ifft(Y1, 'symmetric');  % Reconstruct the time series
% s=filtered_time_series;n_points=length(s);
% 
% 


