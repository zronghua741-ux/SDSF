function turning_point = detect_turning_point_second_derivative(x,y)
%     % 计算一阶和二阶导数
%     dy = diff(y) ./ diff(x);
%     ddy = diff(dy) ./ diff(x(1:end-1));
% 
%     % 平滑二阶导数（可选）
%     ddy_smooth = smoothdata(ddy, 'movmean', 5);
% 
%     % 查找二阶导数变化最大的位置
%     [~, idx] = max(abs(ddy_smooth));
%     turning_point = idx + 1; % 索引补偿
% end


dy = diff(y); 
d2y = diff(dy);
inflection_points = find(d2y(1:end-1) .* d2y(2:end) < 0); 


turning_point=inflection_points(1);

% figure;
% plot(x, y);
% hold on;
% plot(x(turning_point), y(turning_point), 'ro');
% xlabel('X-axis');
% ylabel('Y-axis');
% title('Curve with Inflection Points');