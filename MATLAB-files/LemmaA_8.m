function LemmaA_8
    pair = [];

    a = sym('a'); b = sym('b');
    bb = 1 / sym(10); cc = 51 / sym(50);
    d1 = 1 - a; d2 = 1 - 2*a;

    f = 5600*(cc*L1ab(a,b) - L1ab(a,bb));
    g = 51*b^2/(a^2+b^2)/(d1^2+b^2)*(8*(a*d1 - b^2)^2 + b^2) ...
        + 2/(1+100*a^2)/(1+100*d1^2)*( ...
            176 + 201*d2^2 + 400*a^2*d1^2*(27+25*d2^2));
    pair = [pair [f; g]];

    f = 43200*(cc*L2ab(a,b) - L2ab(a,bb));
    g = 51*b^2/(a^2+b^2)/(d1^2+b^2)*(32*(a*d1 - b^2)^2 + 5*b^2) ...
        + 2/(1+100*a^2)/(1+100*d1^2)*( ...
            679 + 804*d2^2 + 1600*a^2*d1^2*(27+25*d2^2));
    pair = [pair [f; g]];

    f = 19920000*(d1 + a^2 + b^2)*(cc*L3ab(a,b) - L3ab(a,bb));
    g = 2/(1+100*d1+100*a^2)*( ...
            33 + 68950*d2^2 + a*d1*b^2*(12036427 + 8627300*a*d1) ...
        ) + 1139*a*d1 + 2435*d2^2 ...
        + 100*a^2*d1^2*(1 + 12*d2^2 + 4944*b^2) ...
        + 3*d2^2*b^2*(34417 + 61200*b^2) + 7650*b^4*(21 + 32*b^2);
    pair = [pair [f; g]];

    for p = pair
        if simplifyFraction(p(1) - p(2)) ~= 0
            error('There is something wrong.');
        end
    end
    disp('It is all right.');
end
