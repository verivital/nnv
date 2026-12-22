function s = prob_percent(p)
% prob_percent - percentage of p as text, never below p, with at least two decimals
    digits = 2;
    if p > 0 && p < 1e-3
        digits = 1 - floor(log10(100*p));
    end
    s = sprintf('%.*f', digits, ceil(100*p*10^digits - 1e-9)/10^digits);
end
