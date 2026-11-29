function Results = DCSVR_Process(day1MU,daynMU,pre_dayn_data_sEMG,day1_force,day1_MVC,dayn_force,dayn_MVC,exFactor,lambda_boot,Dischargetolerance)
% DCSVR: regularized initialization + non-overlapping single-path DP
%        + iterative separation-vector reconstruction.
% varargin is retained only for compatibility with previous calls.

    fs = 2048;
    winSec = 0.6;
    maxIter = 45;
    usewhich = 1;

    nMU = size(day1MU.Ctx,2);
    eSig = extend(pre_dayn_data_sEMG,exFactor);
    eSig = eSig(:,exFactor/2:end-exFactor/2);
    Cxx = eSig*eSig'/size(eSig,2);
    Cxx = (Cxx+Cxx')/2;
    RegC = Cxx+lambda_boot*eye(size(Cxx,1));

    Results = repmat(struct('TP_ratio',nan,'RoA',nan,'F1',nan,'day1pulse',[],'daynpulses',[],'refPulses',[],'PNRs',nan,'SILs',nan,'k',0,'converged',false,'runtime',nan),1,nMU);

    for m = 1:nMU
        refPulse = []; % Evaluation only; optional for tracking.
        if isfield(daynMU,'MUPulses') && numel(daynMU.MUPulses)>=m
            refPulse = daynMU.MUPulses{m};
        end
        Results(m).day1pulse = day1MU.MUPulses{m};
        Results(m).refPulses = refPulse;
        % -------- Initialization --------
        w0 = normalize_vec(RegC\day1MU.Ctx(:,m));
        dec = directdecomp(pre_dayn_data_sEMG,w0,zeros(1,2),exFactor,2);
        pulses = dec.MUPulses{1};
        if (CoVISI(pulses,fs)>daynMU.Covonline &&dec.PNRs<daynMU.PNRonline &&numel(daynMU.MUPulsesonline)>50) || numel(pulses)<50
            usewhich = 0;
            pulses = daynMU.MUPulsesonline;
            if iscell(pulses)
                pulses = pulses{m};
            end
        end
        
        if isempty(pulses)
            break; %如果没有脉冲进入流程，直接break，统计量都是nan
        end

        tStart = tic;
        Band = make_day1_rate_band_v2(day1MU.MUPulses{m},day1_force,day1_MVC,dayn_force,dayn_MVC,Dischargetolerance,[0,30],0);
        % -------- Iterative reconstruction --------
        success = false;
        processdec = cell(1,maxIter);
        newcov = nan(1,maxIter);
        for k = 1:maxIter
            keepPulse = select_window_pulses(pulses,Band,winSec,fs);
            if isempty(keepPulse)

                break;
            end
            ctx = normalize_vec(mean(eSig(:,keepPulse),2));
            w = Cxx\ctx;
            decNew = directdecomp( pre_dayn_data_sEMG,w,zeros(1,2),exFactor,2);
            newPulses = decNew.MUPulses{1};
            if numel(newPulses)<2
                break;
            end
            covNow = CoVISI(newPulses,fs);
            if ~isfinite(covNow)
                break;
            end
            newcov(k) = covNow;
            processdec{k} = decNew;
            if k>1 && ~isempty(pulses)
                similarity = RoA(pulses,newPulses,100,2);
            else
                similarity = 0;
            end
            pulses = newPulses;
            dec = decNew;
            if k>1 && similarity>=0.95
                success = true;
                break;
            end
        end

        % -------- Rollback on nonconvergence --------
        if ~success
            [minCov,minIdx] = min(newcov,[],'omitnan');
            if ~isempty(minIdx) && isfinite(minCov)
                dec = processdec{minIdx};
                pulses = dec.MUPulses{1};
                Results(m).daynpulses = pulses;
                Results(m).PNRs = dec.PNRs;
            else %第一次选就keeppulses就为空就进这个判断
                Results(m).daynpulses = pulses;
                if usewhich
                    Results(m).PNRs = dec.PNRs;
                else
                    Results(m).PNRs = daynMU.PNRonline;
                end
            end
        else
            Results(m).daynpulses = pulses;
            Results(m).PNRs = dec.PNRs;
        end
        Results(m).k = k;
        Results(m).converged = success;
        Results(m).runtime = toc(tStart);
        if isempty(pulses) || isempty(refPulse)
            continue;
        end
        % -------- Evaluation --------
        isTP = labelTP_byRoA(refPulse,pulses,100,2);
        Results(m).TP_ratio = sum(isTP)/numel(pulses);
        Results(m).RoA = RoA(refPulse,pulses,100,2);
        [~,~,~,Results(m).F1] = pulseAcc(pulses,refPulse,100,2);
    end
end


function keepPulse = select_window_pulses(pulses,Band,winSec,fs)
% Non-overlapping windows; one optimal DP path per window.
    keepPulse = [];
    if numel(pulses)<2
        return;
    end
    tBand = Band.spike_time;
    rMid = (Band.y_lowRate+Band.y_highRate)/2;
    winLen = round(winSec*fs);
    windowstime = pulses(1):winLen:pulses(end);
    keepMask = false(size(pulses));
    for t1 = windowstime
        ids = find(pulses>=t1 & pulses<t1+winLen);
        if numel(ids)<2
            continue;
        end
        rates = rMid(tBand>=t1 & tBand<t1+winLen);
        if isempty(rates)
            continue;
        end
        kRef = round(mean(rates,'omitnan')*winSec);
        if ~isfinite(kRef)
            continue;
        end
        kList = kRef+(-1:1);
        kList = unique(kList(kList>=2 & kList<=numel(ids)));
        if isempty(kList)
            continue;
        end
        best = solve_window_dp(pulses(ids),kList,tBand,rMid,Band.y_lowRate,Band.y_highRate,fs);
        if isempty(best)
            continue;
        end
        keepMask(ids(best)) = true;
    end
    keepPulse = pulses(keepMask);
end

function best = solve_window_dp(p,kList,tBand,rMid,rLow,rHigh,fs)
% Single optimal path over all allowed K.
    n = numel(p);
    edge = inf(n,n);
    for a = 1:n-1
        for b = a+1:n
            edge(a,b) = edge_cost(p(a),p(b),tBand,rMid,rLow,rHigh,fs);
        end
    end
    Kmax = max(kList);
    dp = inf(Kmax,n);
    pre = zeros(Kmax,n);
    dp(1,:) = 0; % Free starting pulse
    for k = 2:Kmax
        for j = k:n
            for i = k-1:j-1
                cost = dp(k-1,i)+edge(i,j);
                if cost<dp(k,j)
                    dp(k,j) = cost;
                    pre(k,j) = i;
                end
            end
        end
    end
    % Find the minimum-cost path across all allowed lengths.
    best = [];
    cBest = inf;
    bestK = 0;
    bestEnd = 0;
    for k = kList
        [cost,j] = min(dp(k,:));
        if cost<cBest
            cBest = cost;
            bestK = k;
            bestEnd = j;
        end
    end
    if ~isfinite(cBest)
        return;
    end
    % Backtracking
    best = zeros(1,bestK);
    j = bestEnd;
    for k = bestK:-1:1
        best(k) = j;
        if k>1
            j = pre(k,j);
        end
    end
end


function c = edge_cost(p1,p2,tBand,rMid,rLow,rHigh,fs)
% Day 1-derived discharge-rate constraint cost.
    rate = fs/(p2-p1);
    mask = tBand>=p1 & tBand<=p2;
    ref = mean(rMid(mask),'omitnan');
    lo = mean(rLow(mask),'omitnan');
    hi = mean(rHigh(mask),'omitnan');
    penalty = 0;
    if isfinite(lo) && rate<lo
        penalty = abs(log(rate/lo));
    elseif isfinite(hi) && rate>hi
        penalty = abs(log(rate/hi));
    end
    c = abs(log(rate/ref))+penalty;
end


function y = normalize_vec(x)
    n = norm(x);
    if n<eps
        y = x;
    else
        y = x/n;
    end
end
