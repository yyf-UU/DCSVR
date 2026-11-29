function NewPulseInd = remRepeatedInd(PulseSeq,PulseInd,limit)
% NewPulseInd = remRepeatedInd(PulseSeq,PulseInd,limit);
%
% Checks the interpulse distance of pulses contained in "PulseInd".
% If the interpulse distances drops below the "limit" the powers of 
% two investigated subsequent pulses are compared and the pulse 
% with the smallest power is left out.  
% 
% Inputs: 
%   PulseSeq - tested sequence of pulses
%   PulseInd - time positions of tested pulses.
%   limit - the lower limit of allowed interpulse distance
% Outputs:
%   NewPulseInd - new (filtered) time positions of pulses
%这段 MATLAB 代码定义了一个名为remRepeatedInd的函数，其主要功能是对输入的脉冲序列中时间位置相近的脉冲进行筛选。具体而言，它会检查PulseInd中所记录的脉冲时间位置，若两个相邻脉冲之间的时间间隔小于给定的limit，则比较这两个脉冲的功率（通过PulseSeq获取），并剔除功率较小的脉冲，最终返回筛选后的脉冲时间位置。

r = length(PulseInd);
PulseInd = sort(PulseInd);
tmp = zeros(1,length(PulseInd));
NewPulseInd = tmp;
pulse_step = 1;
NewPulseInd(1) = -inf;

if (r<2)
    NewPulseInd = PulseInd;
    return 
end 

k = 1;
while k < r
    while (k<r && (PulseInd(k)-NewPulseInd(pulse_step))<limit)    % find the first position
        k = k+1;
    end 
    first = k;
    tmp_step = 1;
    tmp(tmp_step) = PulseSeq(PulseInd(k));
    while (k<r && (PulseInd(k+1)-PulseInd(first))<limit)
        % compare the next index(first+1) value and the present(first)
        % index value, if the difference is over the limit, no operation
        % will be executed. if the difference drops below the limit, the
        % next index(first+1) will be compared with first index. the
        % loop stops until finding a index distance over the limit
        tmp_step = tmp_step+1;
        tmp(tmp_step) = PulseSeq(PulseInd(k+1));
        k = k+1;
    end 
    % compare the index and find the maximum value (highest power)
    [~,i] = max(tmp(1:tmp_step));
    pulse_step = pulse_step+1;
    NewPulseInd(pulse_step) = PulseInd(first-1+i);
    k = k+1;
end 

if (PulseInd(end)-PulseInd(end-1)>limit) && ismember(PulseInd(end), NewPulseInd)
    pulse_step = pulse_step+1;
    NewPulseInd(pulse_step) = PulseInd(end);
end 
NewPulseInd = NewPulseInd(2:pulse_step);  % the index is the array number

