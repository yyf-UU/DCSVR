function PNRs = pnr(pulses,IPTs)
% this function calculate the pulse-to-noise ratio of spike trains
% INPUT:
%   pulses: the spike train in the format of vector or cell
%   IPTs: the estimated innervated pulse train from which the spike train is extracted

if iscell(pulses)
    PNRs = zeros(1,length(pulses));
    for mu = 1:length(pulses)
        spikeInd = pulses{mu};
        tTs = IPTs(mu,:);
        PNRs(mu) = 10*log10(mean(tTs(spikeInd).^2)/mean(tTs(setdiff([1:length(tTs)],spikeInd)).^2));
    end
else
    spikeInd = pulses;
    tTs = IPTs;
    PNRs = 10*log10(mean(tTs(spikeInd).^2)/mean(tTs(setdiff([1:length(tTs)],spikeInd)).^2));
end

