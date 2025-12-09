
function j = jacobi(m, n)
    if mod(n, 2) == 0
        error('n must be odd');
    end
    m = mod(m, n);
    if m == 0
        j = 0;
    elseif m == 1
        j = 1;
    elseif mod(m, 2) == 0
        if mod(n, 8) == 1 || mod(n, 8) == 7
            j = jacobi(m / 2, n);
        else
            j = -jacobi(m / 2, n);
        end
    else
        if mod(m, 4) == 3 && mod(n, 4) == 3
            j = -jacobi(n, m);
        else
            j = jacobi(n, m);
        end
    end
end
