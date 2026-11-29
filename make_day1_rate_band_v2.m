function Band = make_day1_rate_band_v2(day1Pulses, day1_force,day1_MVC,day2_force,day2_MVC,Dischargetolerance,timelen ,draw)
% 根据 day1 pulse 序列生成“主体放电率带”
% INPUT
%   day1Pulses : day1 某个 MU 的 pulse 序列（样本点）
%   fsEMG      : 采样率，例如 2048
%   timelen    : [tStart tEnd]，单位 s，例如 [0 30]
%   draw       : 1/0 是否画图
    if nargin < 5
        draw = 0;
        Dischargetolerance = 0.2;
        timelen = [0 30];
    end
    fsEMG = 2048;
    % -------- day1 离散瞬时放电率点 --------
    isi = diff(day1Pulses);          % ISI, unit: second
    useISI = isi >= 0.030*2048 & isi <= 0.200*2048;    % 30 ms ~ 200 ms
    interval_index_all = (day1Pulses(1:end-1) + day1Pulses(2:end)) / 2;
    Rate_all = fsEMG ./ diff(day1Pulses);
    interval_index = interval_index_all(useISI);
    Ratetime = interval_index / fsEMG;
    Rate = Rate_all(useISI);

    % -------- 一些固定参数 --------
    dt = 0.5;          % 简单平滑
    halfWin = 0.3;   % 半窗：tNow ± halfWin 内的点
    tolerance = 0.1;  %允许招募变化20%
    
    % 对齐力想的办法
    [rt1,t1] = Recruit_Threshold(day1Pulses,day1_force,day1_MVC,2048,200,0);

    rt2_left = rt1*(1-tolerance)/day2_MVC;
    rt2_right = rt1*(1+tolerance)/day2_MVC;
    
    tol = 0.002;   % 允许的误差范围（根据你的力单位调整）  
    idx = find(abs(day2_force - rt1/day2_MVC) <= tol);
    idx = idx(idx<=3000);
    count = 2;
    while isempty(idx) && count <= 10
        count = count+1;
        idx = find(abs(day2_force - rt1/day2_MVC) <= count*tol);
        idx = idx(idx<=3000);
    end
    if isempty(idx)
        t2 = t1;
    else
        if length(idx) >= 2
            if idx(2)-idx(1)>100
                idx = idx(1);
            else
                idx = (idx(1)+idx(2))/2;
            end
        end
        t2 = round(mean(idx)/200*2048);
    end
    if t2<4*2048
        t2 = t1;
    end


    idx_left = find(abs(day2_force - rt2_left) <= tol);
    idx_left = idx_left(idx_left<=3000);
    count = 2;
    while isempty(idx_left) && count <= 10
        count = count+1;
        idx_left = find(abs(day2_force - rt2_left) <= count*tol);
        idx_left = idx_left(idx_left<=3000);
    end

    if isempty(idx_left)
        t2_left = t2;
    else
        if length(idx_left) >= 2
            if idx_left(2)-idx_left(1)>100
                idx_left = idx_left(1);
            else
                idx_left = (idx_left(1)+idx_left(2))/2;
            end
        end
        t2_left = round(mean(idx_left)/200*2048);
    end
    if t2<t2_left || t2_left<4*2048
        t2_left = t2;
    end

    idx_right = find(abs(day2_force - rt2_right) <= tol);
    idx_right = idx_right(idx_right<3000);
    count = 2;
    while isempty(idx_right) && count <= 10
        count = count+1;
        idx_right = find(abs(day2_force - rt2_right) <= count*tol);
        idx_right = idx_right(idx_right<3000);
    end

    if isempty(idx_right)
        t2_right = t2;
    else
        if length(idx_right) >= 2
            if idx_right(2)-idx_right(1)>100
                idx_right = idx_right(1);
            else
                idx_right = (idx_right(1)+idx_right(2))/2;
            end
        end
        t2_right = round(mean(idx_right)/200*2048);
    end
    if t2_right<t2 || t2_right<4*2048
        t2_right = t2;
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    tGrid = floor(Ratetime(1)):dt:ceil(Ratetime(end));
    nGrid = numel(tGrid);
    
    lowRate = nan(1, nGrid);  
    centerRate = nan(1, nGrid);
    highRate = nan(1, nGrid);
    
    % -------- 在每个局部时间窗里直接用所有合理 ISI --------
    for k = 1:nGrid
        tNow = tGrid(k);
    
        useMask = (Ratetime >= tNow - halfWin) & (Ratetime <= tNow + halfWin);
    
        yNow = Rate(useMask);
        yNow = yNow(isfinite(yNow) & yNow > 0);
    
        if isempty(yNow)
            highRate(k) = NaN;
            centerRate(k) = NaN;
            lowRate(k) = NaN;
            continue;
        end
    
        centerRate(k) = mean(yNow);
    
        highRate(k) = (1+Dischargetolerance) * centerRate(k);
        lowRate(k)  = (1-Dischargetolerance) * centerRate(k);
    end

    % -------- 输出 --------
    Band.TimeGrid = tGrid*2048;
    Band.Time = Band.TimeGrid(1):1:Band.TimeGrid(end);
   
    valid = isfinite(centerRate) & centerRate > 0;

    if sum(valid) < 2
        error('Insufficient valid discharge-rate points.');
    end
    % 填补局部缺失位置
    highRate = fillmissing(highRate, 'linear', 'EndValues', 'nearest');
    lowRate  = fillmissing(lowRate,  'linear', 'EndValues', 'nearest');
    y_highRate_extend = interp1(Band.TimeGrid, highRate, Band.Time, 'pchip');%平滑插值
    y_lowRate_extend = interp1(Band.TimeGrid, lowRate, Band.Time, 'pchip');%平滑插值
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    offset_all = t1-t2; %大于0要往左移，小于零往右移
    offset_left = t2-t2_left;
    offset_right = t2_right-t2;
    
    Band.Time_align = Band.Time-offset_all;
    Band.Time_left = Band.Time_align-offset_left;
    Band.Time_right = Band.Time_align+offset_right; %y一样
    
    spike_time = Band.Time_left(1):1:Band.Time_right(end);
    % 三个时间平移版本，未覆盖位置使用 NaN
    Y_highmatrix = [y_highRate_extend, nan(1,offset_left+offset_right);nan(1,offset_left), y_highRate_extend, nan(1,offset_right);nan(1,offset_left+offset_right), y_highRate_extend];
    Y_lowmatrix = [y_lowRate_extend, nan(1,offset_left+offset_right);nan(1,offset_left), y_lowRate_extend, nan(1,offset_right);nan(1,offset_left+offset_right), y_lowRate_extend];
    y_highRate = max(Y_highmatrix, [], 1, 'omitnan');
    y_lowRate  = min(Y_lowmatrix, [], 1, 'omitnan');

    Band.y_highRate = movmean(y_highRate, fsEMG/4);
    Band.y_lowRate = movmean(y_lowRate, fsEMG/4);
    Band.spike_time = spike_time;
    Band.y_refRate = (Band.y_highRate+Band.y_lowRate)/2;

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 记得剔除
%     p1 = day1Pulses;
%     isi = diff(p1);
%     rConst = mean(2048./isi,'omitnan');
%     alpha = 0.20;
%     % 仅替换原 Band 中有效的放电率约束区域
%     validBand = isfinite(Band.y_lowRate) & ...
%                 isfinite(Band.y_highRate) & ...
%                 Band.y_lowRate > 0 & Band.y_highRate > 0;
%     if isfinite(rConst)
%         Band.y_lowRate(validBand)  = (1-alpha)*rConst;
%         Band.y_highRate(validBand) = (1+alpha)*rConst;
%     end
%     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Plot discharge-rate band without background filling
    if draw
        fs = 2048;
        x_rate = interval_index(:) / fs;
        y_rate = Rate(:);
        x_band = Band.spike_time(:) / fs;
        y_low  = Band.y_lowRate(:);
        y_high = Band.y_highRate(:);
        y_mid = (y_low + y_high) / 2;
        figure('Color','w','Position',[100 100 760 360]);
        hold on;
        plot(x_band, y_high, '-', 'Color',[0.20 0.20 0.20], 'LineWidth',2.0);
        plot(x_band, y_low, '-', 'Color',[0.20 0.20 0.20], 'LineWidth',2.0);
        plot(x_band, y_mid, '--','Color',[0.45 0.45 0.45],'LineWidth',1.2);
        scatter(x_rate, y_rate, 18,'MarkerFaceColor',[0 0 0],'MarkerEdgeColor','none','MarkerFaceAlpha',0.70);
        xlim([0 timelen(2)]);
        ymax = max([y_rate; y_high],[],'omitnan');
        ylim([0 ymax * 1.08]);
        xticks(0:5:timelen(2));
        xlabel('Trial Time (s)','FontSize',15,'FontName','Arial');
        ylabel('');
        set(gca,'YTick',[]);
        ax = gca;
        ax.YColor = 'none';
        set(gca, 'TickDir','in', 'FontSize',13, 'FontName','Arial', 'LineWidth',1.3, 'Box','off', 'Color','w');
        ax.XColor = [0 0 0];
        grid off;
        set(gca,'Layer','top');
        hold off;
    end
end