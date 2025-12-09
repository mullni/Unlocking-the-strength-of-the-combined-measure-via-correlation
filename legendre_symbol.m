
function j = legendre_symbol(a, p)
    a = mod(a, p);
    if a == 0
        j = 0;
    else
        j = jacobi(a, p);
    end
end

function j = jacobi(a, n)
% Calculates the Jacobi symbol (a/n)
if mod(n, 2) == 0 || n < 1
    error('n must be an odd positive integer.');
end
a = mod(a, n);
j = 1;
while a ~= 0
    while mod(a,2) == 0
        a = a / 2;
        r = mod(n,8);
        if r == 3 || r == 5
            j = -j;
        end
    end
    tmp = a;
    a = n;
    n = tmp;
    if mod(a,4) == 3 && mod(n,4) == 3
        j = -j;
    end
    a = mod(a, n);
end
if n == 1
    j = j;
else
    j = 0;
end
end