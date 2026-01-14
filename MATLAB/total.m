function filtered_time_series=total(x)
%x是单变量时间序列，y是得到的整体趋势
%%%%%编程思路
%1.进行傅里叶变换
%2.对频谱图进行趋势提取
%3.确立趋势转折点
%4.保留有用的趋势成分
%5.进行反傅里叶变换

[P1,P2,f]=fourier(x);%傅里叶变换
x_loess=Losse(P1,0.5);%趋势提取
xl=1:length(x_loess);xl=xl';
turning_point = detect_turning_point_second_derivative(xl, x_loess);

% index=1;
% %首先判断当前提取的趋势可不可行
% ff=50;
% for i=turning_point:turning_point+ff %看后面是不是整体都比前面的值小,理论上越往右效果越差
%     F=P2;
%     F(i+1:end)=0;
%     filtered_time_series = ifft(F, 'symmetric');  % Reconstruct the time series
%     %此时基于得到的结果计算指标
%     [SE,k]=breaking_point(filtered_time_series);
%      z1(index)=time_span(SE,x,k);
%      index=index+1;
%     F=[];filtered_time_series=[];SE=[];k=[];
% end
% index=1;
% in=zeros(1,2);
% for i=1:length(z1)
%     if z1(i)<z1(1) %说明此时提取的整体趋势效果不好
%         in(index,1)=i;
%         in(index,2)=z1(i);
%     end
% end
% if sum(in(1,:))==0
%     turning_point=turning_point;
% else
%     turning_point+find(in(:,2)==min(in(:,2)))-1;
% end
% 
% %%%%%%%%%%%以上都是为了确定初始提取的整体趋势的有效性
% 
% %%为了使提取的趋势更加平滑，我们基于DTW距离选定最终的整体趋势(往前）
% index=1;
% for i=1:turning_point
%     F=P2;
%     F(i+1:end)=0;
%     filtered_time_series = ifft(F, 'symmetric');  % Reconstruct the time series
%     %此时基于得到的结果计算指标
%     [SE,k]=breaking_point(filtered_time_series);
%     z1(index)=time_span(SE,x,k);
%     D(index)=DTW(filtered_time_series,x);
%     index=index+1;
%     F=[];filtered_time_series=[];SE=[];k=[];
% end
% 
% 
% 
% for i=1:length(D)-1
%     d(i)=D(i+1)-D(i);
% end %首先计算一阶差分
% 
% if length(d)==1
%     point=1;
% else
%     for i=length(d):-1:2
%     d1=d(i:end);
%     if abs(d(i-1))>5*max(d1)
%         point=i;
%         break
%     end
%     d1=[];
% end
% end




% for i=length(D):-1:2
%     d1=D(i:end);d2=max(d1);
%     if abs(D(i-1))>2*d2
%         point=i;
%     end
%     d1=[];
% end


point=turning_point;



F=P2;
F(point+1:end)=0;
filtered_time_series = ifft(F, 'symmetric');  % Reconstruct the time series

figure 
plot(x)
hold on
plot(filtered_time_series)
    






% second_diff = diff(first_diff);     % 二阶差分


% w=[];
% for i=length(D)-1:-1:2
%     d1=abs(D(i)-D(i+1));
%     d2=abs(D(i)-D(i-1));
%     w=[w abs(d1-d2)];
% end



% for i=length(D)-1:-1:2
%     d1=D(i:end);
%     d2=D(i-1:i);
%     k1=(D(end)-D(i))/(length(D)-i);
%     k2=(D(i)-D(i-1))/1;
%     theta_radian1 = atan(k1);
%     theta_radian2 = atan(k2);
%     % 将弧度转换为角度
%     theta_degree1 = rad2deg(theta_radian1);
%     theta_degree2 = rad2deg(theta_radian2); 
%     if abs(abs(theta_degree1) -abs(theta_degree2 ))>90
%         point=i;
%         break;
%     end
% end
% 


% index=1;
% for i=length(D):-1:2
%      d(index)=D(i)-D(i-1);
%      index=index+1;
% end
% 
% d=abs(d);
% me=mean(d(1):d(2));
% for i=3:length(d) %看d中的哪个点有问题
%     if d(i)>2*me
%         break;
%     else
%         me=mean(d(1):d(i));
%     end
% end
% 
% 

% index=1;
% %首先判断是向左还是向右，如果向右是的值更大，则向右进行，
% for i=turning_point-ff+62:turning_point+ff
% 
% % % 可视化
% % figure;
% % plot(xl,x_loess, '-b', 'LineWidth', 1.5); hold on;
% % if ~isnan(turning_point)
% %     plot(xl(turning_point), x_loess(turning_point), 'ro', 'MarkerSize', 8, 'LineWidth', 2);
% %     text(xl(turning_point), x_loess(turning_point), ' 转折点', 'VerticalAlignment', 'bottom');
% % end
% % xlabel('xl');
% % ylabel('x_loess');
% % title('曲线转折点检测 (二阶导数法)');
% % grid on;
% % 
% F=P2;
% F(i+1:end)=0;
% filtered_time_series = ifft(F, 'symmetric');  % Reconstruct the time series
% %此时基于得到的结果计算指标
% [SE,k]=breaking_point(filtered_time_series);
% z1(index)=time_span(SE,x,k);
% D(index)=DTW(filtered_time_series,x);
% index=index+1;
% F=[];filtered_time_series=[];SE=[];k=[];
% end
% % 
% % figure
% % plot(x)
% % hold on 
% % plot(filtered_time_series)
% 
