function [spikeInd,SIL,C] = spikeExtraction(IPT,fsamp)
tmpInd = isnan(IPT);
if sum(tmpInd)==length(IPT)
    spikeInd = [];
    SIL = 0;
    C = [];
    return;
end
PulseDistance = round(fsamp/100); %四舍五入-20
% PulseDistance = 40;

[idx,rawC,sumd,D] = kmeans(IPT,2,'start',[mean(IPT);0]);%'start'用于指定初始质心的选择方法。'start'后面需要跟一个初始质心矩阵。
% [idx,rawC,sumd,D] = kmeans(IPT,2,'start',[mean(IPT);0],'OnlinePhase','on');
% [idx,rawC,sumd,D] = kmeans(IPT,2);

% idx：一个列向量，其长度等于IPT中的数据点数量。idx中的每个元素表示对应的数据点被分配到的簇的编号，取值范围是从 1 到指定的簇的数量（这里是 2）。
% ★rawC：一个矩阵，其行数等于指定的簇的数量（这里是 2，由传参决定）。rawC中的每一行代表一个簇的质心的坐标。
% sumd：一个列向量，其长度等于指定的簇的数量（这里是 2）。sumd中的每个元素表示对应簇内所有数据点到该簇质心的距离之和。
% D：一个矩阵，其行数等于IPT中的数据点数量，列数等于指定的簇的数量（这里是 2）。D中的每个元素D(i,j)表示第i个数据点到第j个簇质心的距离。
%根据文章，sj的各点根据幅值分为两类，幅值高的当作放电脉冲，幅值低的当作基线噪声
% D = sqrt(D);

Ind1 = find(idx==1); %属于第一个簇的位置
Ind2 = find(idx==2); %属于第二个簇的位置
% sum_intraCluster = sum(sumd);
% sum_interCluster = sum(D(Ind2,1))+sum(D(Ind1,2));
% SIL = abs(sum_intraCluster-sum_interCluster)/max(sum_intraCluster,sum_interCluster);

if rawC(1)<rawC(2)%比较哪一类是放电脉冲，肯定是质心位置高的
    spikeInd = remRepeatedInd(IPT,Ind2,PulseDistance);
%     silInd = setdiff([1:length(IPT)],spikeInd);
else
    spikeInd = remRepeatedInd(IPT,Ind1,PulseDistance);
%     silInd = spikeInd;
end
% 比较两个簇的质心大小，如果 rawC(1) < rawC(2)，则认为簇 2 包含尖峰信号，调用 remRepeatedInd 函数去除重复的尖峰信号；否则，认为簇 1 包含尖峰信号。
% spikeInd有用的放电点

% C(1) = max(rawC);
% C(2) = min(rawC);

C(1) = mean(IPT(spikeInd));
C(2) = mean(IPT(setdiff([1:length(IPT)],spikeInd)));%找出在前者却不在后者的元素
% C(1)：尖峰信号的均值。
% C(2)：基线噪声中心

% mean(IPT(Ind1))

D(:,1) = abs(IPT-C(1));
D(:,2) = abs(IPT-C(2));

flag = ones(length(idx),1);
flag(spikeInd) = -1;

SIL = mean(((D(:,1)-D(:,2)).*flag)./max(D,[],2));

% mean(IPT(Ind2))