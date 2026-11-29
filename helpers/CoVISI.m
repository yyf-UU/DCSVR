function [CoV,CoVrec] = CoVISI(Pulses,fsamp,draw)
% -- Created by CC --
% this function calculates the coefficient of variation for the interspike
% interval(ISI), calculated as Standard error divided by mean ISI
%
% INPUT
%   Pulses: the discharge index of each MU as cells
%   fsamp: sampling rate
%   timelen: the time epoch used to calculate
%
% OUTPUT
%   CoV: coefficient of variation for the interspike interval
%   CoVrec: the self-consisitency measure of ISI
%
% [1] Holobar, A, et al. "Experimental analysis of accuracy in the
% identification of motor unit spike trains from high-density surface EMG."

% calculate the discharge rate of each MU
if nargin < 3
    draw = 0;
end

% DR = DischRate_hann(Pulses,fsamp,[0,10],0,draw);
% [Be,Ae] = butter(4,3/fsamp*2,'low'); % the low-pass filter


if ~iscell(Pulses)
    Pulses = {Pulses};
end



ave = zeros(1,length(Pulses));
SD = zeros(1,length(Pulses));
CoV = zeros(1,length(Pulses));

for i = 1:length(Pulses)
%     tmp = Pulses{i}(find(Pulses{i}<timelen(2)*fsamp & Pulses{i}>timelen(1)*fsamp));
    ISI = diff(Pulses{i}); % interspike interval   直接计算出了相邻放电时刻的间隔
    ISI(find(ISI>1*fsamp)) = []; %简单过滤，间隔过大的忽略掉
    ave(i) = mean(ISI); %求均值
    SD(i) = std(ISI,1); %求标准差
    CoV(i) = SD(i)/ave(i); %计算放电间隔的分布系数
    % filter the discharge rate 
%     DR_filter(i,:) = filter(Be,Ae,DR(i,:));
    % Mid(i) =  median(DR{i});
    % if Mid(i)<=40 && Mid(i)>=6
    %     flag = 0;
    % else
    %     flag = 1;
    % end
    % CoVrec(i) = 100*(flag+CoV(i));
end


