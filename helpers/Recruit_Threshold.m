function [RTvector,Tim,pic] = Recruit_Threshold(Pulses,force,MVC,fsamp,fsforce,draw)
    %时长大于200ms的脉冲不算
    time = 30;%%%%%%%%%%%%%%%%%%% 实验数据时长
    if ~exist('fsamp','var')
        fsamp = 2048;
    end
    if ~exist('fsforce','var')
        fsforce = 200;
    end
    if ~exist('draw','var')
        draw = 0;
    end
    %%力的传感器采样频率需得知 length(force_data)/time
    %%单位需注意有的是%MVC 有的是Nm 有的是N
    if ismatrix(Pulses) && ~iscell(Pulses) %行MU 列pulse
        Pulses = spiketrain2cell(Pulses);
    end
    
    fc = 4;  % Hz
    [b,a] = butter(4, fc/(fsforce/2), 'low');
    force_data = filtfilt(b, a, force);
  
    if iscell(Pulses) %一般是
        RTvector = zeros(1,length(Pulses));
        Tim = zeros(1,length(Pulses));
        for mu = 1:length(Pulses)
            if ~isempty(Pulses{mu})
                tmppulses = Pulses{mu};
                isi = diff(tmppulses);
                if length(isi)<5
                    RTvector(mu) = nan;
                    Tim(mu) = nan;
                    continue;
                end
                while isi(1)>0.2*fsamp || sum(isi(1:4))>0.2*fsamp*4%200ms超出的才会算
                    tmppulses(1) = [];
                    isi = diff(tmppulses);
                    if length(isi)<5
                        RTvector(mu) = nan;
                        Tim(mu) = nan;
                        break;
                    end
                end
                if length(isi)>=5
                    RTvector(mu) = MVC*mean(force_data( (1:length(force_data)) >= max(tmppulses(1)-fsamp/10,1)/fsamp*200 & (1:length(force_data)) <= (tmppulses(1)+fsamp/10-1)/fsamp*200 ));
%                     RTvector(mu) = MVC*force_data(round(tmppulses(1)/fsamp*fsforce));
                    Tim(mu) = tmppulses(1);
                end
            else
                RTvector(mu) = nan;
                Tim(mu) = nan;
            end
        end
    end

RTvector(RTvector<=0) = 0.01*MVC;



    if draw
%         Pulses = flip(Pulses); %%这里为了图美观反转一下各个MU的顺序，因为放电多的MU总是在后面
        
%         first_spikes = inf(1,length(RTvector));
%         for i = 1:length(RTvector)
%             spikes = Pulses{i};
%             if ~isempty(spikes)
%                 first_spikes(i) = spikes(1);
%             end
%         end
%         [~,sorted_indices] = sort(first_spikes);
%         Pulses = Pulses(sorted_indices);
%         [~,sorted_indices] = sort(RTvector);
%         Pulses = Pulses(sorted_indices);

        screen_size = get(0,'ScreenSize'); 
        figure('Position', screen_size); % 创建图形窗口并设置其位置和大小为屏幕尺寸
    
        x1 = linspace(0, time, length(force_data)); % 对应第一次数据的时间轴，均匀分布在0到30秒
        x2 = linspace(0, time, 61500);      
        colors = lines(length(RTvector)); 
    
        for mu = 1:length(RTvector)
            dischargeTimes = x2(Pulses{mu}(:));
            for t = dischargeTimes
               pic = plot([t, t], [mu - 0.4, mu + 0.4], 'Color', colors(mu, :), 'LineWidth', 1);
               hold on;
            end
        end
        xlim([0 time]);
        yticks(1:length(RTvector));
%         yticklabels(arrayfun(@(x) ['mu#' num2str(x)], sorted_indices(1):sorted_indices(end), 'UniformOutput', false));
%         labels = arrayfun(@(x) ['MU#' num2str(x)], sorted_indices, 'UniformOutput', false);
%         set(gca, 'YTick', 1:length(sorted_indices), 'YTickLabel', labels);

%         labels = arrayfun(@(x) ['MU#' num2str(x)], [18,5,7,16], 'UniformOutput', false);
%         set(gca, 'YTick', 1:length([18,5,7,16]), 'YTickLabel', labels);
        %%% 增加上方空白区域，假设将y轴上限增加10%,设置新的y轴范围 为了美观，无所谓
        current_ylim = ylim;
        new_upper_limit = current_ylim(2) * 1.1; 
        ylim([current_ylim(1), new_upper_limit]); 
        ylabel('MUs','FontSize',20);
        %%
        ax = gca; % 获取当前坐标轴对象
        yyaxis(ax, 'right'); % 明确指定在这个坐标轴对象上切换到右侧y轴
        ylim(ax, [min(force_data), max(force_data)]); 
        pic = plot(x1, force_data, 'k', 'LineWidth', 1.5);
        %%
        %%% 增加上方空白区域，假设将y轴上限增加10%,设置新的y轴范围 为了美观，无所谓
        current_ylim = ylim;
        new_upper_limit = current_ylim(2) * 1.1; 
        ylim([current_ylim(1), new_upper_limit]); 
        ylabel('%MVC','FontSize',20);
        %%
        title("RT with MUs",'FontSize',20);
    else 
        pic = [];
    end

end





