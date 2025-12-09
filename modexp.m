
function r = modexp(base, exp, modp)
    r = 1;
    base = mod(base, modp);
    while exp > 0
        if mod(exp, 2) == 1
            r = mod(r * base, modp);
        end
        base = mod(base * base, modp);
        exp = floor(exp / 2);
    end
end
