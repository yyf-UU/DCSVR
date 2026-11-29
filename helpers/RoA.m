function [r,Lag] = RoA(Ind1,Ind2,Lim,dIPI)
% -- revised on 2023-4-4 -- optimze the selection when more than one sample
% point owning the maximum common spikes: previous-the lowest lag,
% current-the point where there are maximum common spike within the dIPI
% -- Created by CC --
%Lim 100 dIPI 1-2
xcor = zeros(2*Lim+1,1);
for k = -Lim:Lim
    xcor(k+Lim+1) = length(intersect(Ind1,Ind2+k)); %intersect求交集，不断平移Ind2,求两个序列的交集
end
a = find(xcor == max(xcor)); %交集最多的位置
if length(a)>1  %如果有多个交集最多的位置
    %%%%% revised on 2023-4-4 %%%%%
    tmpCom = zeros(1,length(a));
    for i = 1:length(a)
        tmpCom(i) = sum(xcor(max(1,a(i)-dIPI):min(a(i)+dIPI,length(xcor))));
    end
    [~,tmpind] = max(tmpCom);
    a = a(tmpind);
    %%%%% revised on 2023-4-4 %%%%%

%     tmp = abs(a-Lim);
%     [~,tmpind] = min(tmp);
%     a = a(tmpind);

end
A = sum(xcor(max(1,a-dIPI):min(a+dIPI,length(xcor)))); %计算在选定的最佳滞后位置 a 附近 dIPI 范围内的互相关总和 A
if A>min(length(Ind1),length(Ind2))
    A = min(length(Ind1),length(Ind2));
end
Lag = a-Lim-1;%这里稍微变换一下，上方k是从-lim开始的，但是数组索引不能是负的。
r = A/(length(Ind1)+length(Ind2)-A);
end
