function SILs = sil(pulses,IPTs)
% this function calculate the silhouette value of spike trains. 
% Notics: the SIL value is a bit different from the value calculated with
% the decomposition algorithm because of the effect of edge points
% INPUT:
%   pulses: the spike train in the format of vector or cell
%   IPTs: the estimated innervated pulse train from which the spike train is extracted

if iscell(pulses)
    SILs = zeros(1,length(pulses));
    for mu = 1:length(pulses)
        spikeInd = pulses{mu};
        tTs = IPTs(mu,:);
        
%         [idx,rawC,sumd,D] = kmeans(tTs',2,'start',[mean(tTs);0]);
        C(1) = mean(tTs(spikeInd));
        C(2) = mean(tTs(setdiff([1:length(tTs)],spikeInd)));
        
        % mean(IPT(Ind1))
        D = [];
        D(:,1) = abs(tTs-C(1));
        D(:,2) = abs(tTs-C(2));
        
        flag = ones(length(tTs),1);
        flag(spikeInd) = -1;
        
        SILs(mu) = mean(((D(:,1)-D(:,2)).*flag)./max(D,[],2));
    end
else
    spikeInd = pulses;
    tTs = IPTs;
    C(1) = mean(tTs(spikeInd));
    C(2) = mean(tTs(setdiff([1:length(tTs)],spikeInd)));
    
    % mean(IPT(Ind1))
    D = [];
    D(:,1) = abs(tTs-C(1));
    D(:,2) = abs(tTs-C(2));
    
    flag = ones(length(tTs),1);
    flag(spikeInd) = -1;
    
    SILs = mean(((D(:,1)-D(:,2)).*flag)./max(D,[],2));
end


