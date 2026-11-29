function decomps = directdecomp(data,mufilters,centroids,exFactor,flag)
%%%%% written on 2023-12-4 by CC %%%%%
% INPUT
%   data: data for decomposition by pre-calculated mu filters
%   mufilters: cross-correlation vectors or separation vectors (Ctx or W)
%   exFactor: extending factors 10
%   centroids: thresholds for spike extraction
%   flag: 1-mufilter representing ctx, 2-w

decomps.MUPulses = [];
decomps.PNRs = [];
decomps.SILs = [];

edgePoint = exFactor*10;
eSig = extend(data,exFactor);
eSig = eSig(:,exFactor/2:end-exFactor/2);  %这里对齐了61500，数组相乘时对齐
if flag==1 % decomp with ctx
    CorrSig = eSig*eSig'/length(eSig);  %%大C
    invCorrSig = pinv(CorrSig);
    testIPT = mufilters'*invCorrSig*eSig;  %%公式2-9
elseif flag==2 % decomp with w (separation vectors)
    testIPT = mufilters'*eSig;  %%公式2-17
end
testIPT(:,[1:edgePoint,end-edgePoint+1:end]) = 0; 
tic; 
% C_new = [];
for mu = 1:size(testIPT,1)
    t_new = testIPT(mu,:);
    tT = t_new.^2; 
    if  -min(t_new) > max(t_new)
        tT(find(t_new>0)) = 0;
    else
        tT(find(t_new<0)) = 0;
    end 
%     tT = t_new(2:end-1).^2-t_new(3:end).*t_new(1,end-2);
%     tT(find(tT<0)) = 0;

    if flag==1  
        [compInd,~,C] = spikeExtraction(tT(edgePoint+1:end-edgePoint)',2048);
    elseif flag==2
        if sum(centroids(mu,:))==0
            [compInd,~,C] = spikeExtraction(tT(edgePoint+1:end-edgePoint)',2048);%%需要重新聚类
        else
            compInd = find(tT(edgePoint+1:end-edgePoint)>mean(centroids(mu,:)));  %利用之前的聚类中心
        end
        
    end
    
    compInd = compInd+edgePoint;
    compInd = remRepeatedInd(tT,compInd,20); %spikeExtraction中有remove操作了，所以这里有点冗余
    %         compInd = remRepeatedInd(tT,compInd,40);
    %         [compInd,spikeSIL,C] = spikeExtraction(tT(edgepoint+1:end-edgepoint)',fsamp);
    %         compInd = compInd+edgePoint;

    decomps.MUPulses{mu} = compInd;
    decomps.PNRs(mu) = pnr(compInd,tT);
    decomps.SILs(mu) = sil(compInd,tT);
    decomps.Projects(mu,:) = t_new;
    decomps.IPTs(mu,:) = tT;
    if flag==1
        decomps.Centroids(mu,:) = C;
    else
        if sum(centroids(mu,:))==0
            decomps.Centroids(mu,:) = C;
        else
            decomps.Centroids(mu,:) = centroids(mu,:); 
        end
    end
end
