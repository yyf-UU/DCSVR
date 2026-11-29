function Pulses = spiketrain2cell(spikeTrain)
% -- Created by CC --
% this function transfers the spike train in matrix format to the pulses in
% cell format. Each row of spikeTrain contains 0 or 1 at each sample. Only
% the sample point of spike will be saved in the Pulses.

Pulses = cell(1,size(spikeTrain,1));  %获取行数
for mu = 1:size(spikeTrain,1)
    tmpInd = find(spikeTrain(mu,:)>0);
    if ~isempty(tmpInd)
        Pulses{mu} = spikeTrain(tmpInd);
    end
end




