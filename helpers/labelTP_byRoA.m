function isTP = labelTP_byRoA(refPulses, curPulses, lim, dIPI)

    isTP = false(size(curPulses));

    [~, Lag] = RoA(refPulses, curPulses, lim, dIPI);
    curShift = curPulses + Lag;

    refUsed = zeros(size(refPulses));

    for i = 1:length(curShift)
        dv = abs(refPulses - curShift(i));
        cand = find(dv <= dIPI & refUsed == 0);

        if ~isempty(cand)
            [~, ii] = min(dv(cand));
            bestRef = cand(ii);
            isTP(i) = true;
            refUsed(bestRef) = 1;
        end
    end
end
