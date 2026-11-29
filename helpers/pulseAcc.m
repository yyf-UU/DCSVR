function [Se, Fa, r,f1] = pulseAcc(testPulse, truePulse, lim, dIPI)
% -- Created by CC --
% this function calculate the decomposition accuracy of testPulse, compared
% with the referene pulse (truePulse). -- first wittern on 2019-5-14
% OUTPUT:
%   Se: sensitivity
%   Fa: false alarm rate
%   r : rate of agreement

xcor = zeros(2*lim+1,1);
for k = -lim:lim
    xcor(k+lim+1) = length(intersect(testPulse,truePulse+k));
end 
a = find(xcor == max(xcor));
if length(a)>1
    tmp = abs(a-lim);
    [~,tmpind] = min(tmp);
    a = a(tmpind);
end
A = sum(xcor(max(1,a-dIPI):min(a+dIPI,length(xcor))));

TP = A;
FP = length(testPulse)-A;
FN = length(truePulse)-A;

Se = TP/(TP+FN);
Fa = FP/(TP+FP);
r = A/(length(testPulse)+length(truePulse)-A);
Precision = TP/(TP+FP);    % 或者 Precision = 1 - Fa
f1 = 2 * Precision * Se / (Precision + Se);


end
