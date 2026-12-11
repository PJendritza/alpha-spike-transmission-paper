function [nValid, fr] = calc_N_FR_valid_fast(spkTs, validFrom, validTo)
    if isempty(validFrom)
        nValid = 0;
        fr = 0;
        return
    end
    % build alternating edges
    edges = [validFrom(:) validTo(:)]';
    edges = edges(:)';    % [f1 t1 f2 t2 ... fN tN]
    
    % --- START MODIFICATION ---
    % Add Inf as the final edge.
    % This creates a new last bin: [tN, Inf]
    % This forces the *previous* bin [fN, tN) to be right-open,
    % matching the loop's < validTs_to(e) behavior.
    edges(end+1) = Inf;
    % --- END MODIFICATION ---
    
    % histcounts per edge
    c = histcounts(spkTs, edges);
    
    % valid segments are the odd bins 1,3,5,...
    % Bin 1: [f1, t1)
    % Bin 3: [f2, t2)
    % ...
    % Bin 2N-1: [fN, tN) <-- Now correctly right-open
    % Bin 2N: [tN, Inf]  <-- This is the new (invalid) last bin
    nValid = sum(c(1:2:end));
    
    validDur = sum(validTo - validFrom);
    fr = nValid / validDur;
end