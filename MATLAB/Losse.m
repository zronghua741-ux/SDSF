% clc;clear all;close all;
% x1=readmatrix('C:\Users\dell\Desktop\张容华第二篇论文\数据集\TrafficTwoMonth.xlsx');
% x=x1(1:1000,8);
% % % 
% % % x=x1(:,2);
% x=random_walk;"C:\Users\dell\Desktop\张容华第二篇论文\数据集\TrafficTwoMonth.xlsx"
% x=signal;
% x=time_series;
function x_loess=Losse(P1,span)
x=P1;
% 生成示例数据
fs = 1;                    % 采样频率
t = 1:length(x);               % 时间轴

% LOESS 平滑
% span = 0.001;       % 平滑窗口跨度（相对于数据长度的比例）
x_loess = smooth(t, x, span, 'loess');  % 使用 'loess' 方法平滑

% % 绘图
% figure;
% plot(t, x, 'b-', 'DisplayName', '原始信号'); hold on;
% hold on
% plot(t, x_loess, 'r-', 'LineWidth', 1.5, 'DisplayName', 'LOESS 平滑');
% xlabel('时间 (s)');
% ylabel('信号幅值');
% legend;
% title('LOESS 平滑示例');
% grid on;














% hold on  
% % figure;
% % plot(x, y);
% % hold on;
% plot(t(124), x_loess(124), 'ro');
% % xlabel('X-axis');
% % ylabel('Y-axis');
% % title('Curve with Inflection Points');
% 
%  ax = gca;           % 获取当前坐标轴句柄
% ax.XColor = 'none'; % 隐藏X轴
% ax.YColor = 'none'; % 隐藏Y轴
% 
% 
% % 
% % LOESS 平滑
% span = 0.1;       % 平滑窗口跨度（相对于数据长度的比例）
% x_loess = smooth(t, x, span, 'loess');  % 使用 'loess' 方法平滑
% 
% subplot(2,1,2)
% plot(t, x, 'b-', 'DisplayName', '原始信号'); hold on;
% plot(t, x_loess, 'r-', 'LineWidth', 1.5, 'DisplayName', 'LOESS 平滑');
% xlabel('时间 (s)');
% ylabel('信号幅值');
% legend;
% title('LOESS 平滑示例');
% grid on;
% 
