clear;

show := procedure(parameters)
    printf "\n[bits: %o] p : 2^%o x %o - 1", parameters[3], parameters[1], parameters[2];
end procedure;

parameters := [];
for a:= 30 to 62 do
    c := 2^a;
    f := 1;
    p := c * f - 1;
    if IsPrime(p) then
        element := [a, f, #Intseq(p, 2)];
        Append(~parameters, element);
    end if;
    f := 2; // We exclude the three
    while #Intseq(p, 2) ge a do
        f := NextPrime(f);
        p := c * f - 1;
        if IsPrime(p) then
            bits := #Intseq(p, 2);
            element := [a, f, bits];
            Append(~parameters, element);
            break;
        end if;
    end while;
end for;

Sort(~parameters, func<x, y | x[3] - y[3]>);

printf "\n// 2nd set of tentative primes --- [Super]Searcher4";
for element in parameters do
    if element[3] le (element[1] + 7) and element[3] le 50 then
        show(element);
    end if;
end for;

print "";
arguments := "";
for element in parameters do
    if element[3] le (element[1] + 7) and element[3] le 50 then
        // printf "\nsage -python main.py -a %o -f %o -r $n", element[1], element[2];
        // printf "\nsage -python main.py -a %o -f %o -r $n -s", element[1], element[2];
        arguments cat:= "\"" cat IntegerToString(element[1]) cat " " cat IntegerToString(element[2]) cat "\" ";
    end if;
end for;
printf "\ndeclare -a ARGUMENTS_2ND=(%o)\n", arguments;

show := procedure(parameters)
    printf "\n[bits: %o] p : 12^%o x %o - 1", parameters[3], parameters[1], parameters[2];
end procedure;

parameters := [];
for a:= 30 to 62 do
    c := Floor(a / (2.0 * Log(2, 12)) + 0.5);
    f := NextPrime(2^(a - #Intseq(12^c, 2)));
    p := (12 ^ c) * f - 1;
    if IsPrime(p) then
        element := [c, f, #Intseq(p, 2)];
        Append(~parameters, element);
    end if;
    // f := 2; // We exclude the three
    while #Intseq(p, 2) ge a do
        f := NextPrime(f);
        p := (12 ^ c) * f - 1;
        if IsPrime(p) then
            bits := #Intseq(p, 2);
            element := [c, f, bits];
            Append(~parameters, element);
            break;
        end if;
    end while;
end for;

Sort(~parameters, func<x, y | x[3] - y[3]>);

printf "\n\n// 3rd set of tentative primes --- [Super]Searcher12";
for element in parameters do
    if #Intseq(12^element[1], 2) ge (element[3] / 2) and element[3] le 50 and element[3] mod 2 eq 0 then
        show(element);
    end if;
end for;

print "";
arguments := "";
for element in parameters do
    if #Intseq(12^element[1], 2) ge (element[3] / 2) and element[3] le 50 and element[3] mod 2 eq 0 then
        // printf "\nsage -python main.py -a %o -f %o -r $n", element[1], element[2];
        // printf "\nsage -python main.py -a %o -f %o -r $n -s", element[1], element[2];
        arguments cat:= "\"" cat IntegerToString(element[1]) cat " " cat IntegerToString(element[2]) cat "\" ";
    end if;
end for;
printf "\ndeclare -a ARGUMENTS_3RD=(%o)\n", arguments;

show := procedure(parameters)
    printf "\n[bits: %o] p : 2^%o x 3^%o x %o - 1", parameters[4], parameters[1], parameters[2], parameters[3];
end procedure;

parameters := [];
for a:=15 to 32 do
    b := Floor(a / Log(2, 3));
    for f in [5, 7, 11] do
        for c:=0 to 2 do
            for d:=-2 to 0 do
                p := 2^(a + c) * 3^(b + d) * f - 1;
                if IsPrime(p) then
                    element := [a + c, b + d, f, #Intseq(p, 2)];
                    if not element in parameters then 
                        Append(~parameters, element);
                    end if;
                end if;
            end for;
        end for;
    end for;
end for;

Sort(~parameters, func<x, y | x[4] - y[4]>);

printf "\n\n// 4th set of tentative primes --- [Super]Searcher2";
for element in parameters do
    if element[4] le 50 and element[1] ge (element[4] / 2) then
        show(element);
    end if;
end for;

print "";
arguments := "";
for element in parameters do
    if element[4] le 50 and element[1] ge (element[4] / 2) then
        // printf "\nsage -python main.py -a %o -f %o -r $n", element[1], 3^element[2] * element[3];
        // printf "\nsage -python main.py -a %o -f %o -r $n -s", element[1], 3^element[2] * element[3];
        arguments cat:= "\"" cat IntegerToString(element[1]) cat " " cat IntegerToString(3^element[2] * element[3]) cat "\" ";
    end if;
end for;
printf "\ndeclare -a ARGUMENTS_4TH=(%o)\n", arguments;

print "";
exit;