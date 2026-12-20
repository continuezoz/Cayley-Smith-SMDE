function problem = buildSensitivityCase(caseName)
%BUILDSENSITIVITYCASE Create deterministic q/tolerance study problems.

arguments
    caseName (1,1) string
end

switch caseName
    case "sensitivity_normal_real"
        l = 40;
        m = 30;
        A = diag(-linspace(0.5, 8, l));
        B = diag(-linspace(0.3, 6, m));
    case "sensitivity_normal_complex"
        l = 40;
        m = 30;
        A = diag(conjugateSpectrum(l, -0.5, -5, 3));
        B = diag(conjugateSpectrum(m, -0.3, -4, 2));
    case "sensitivity_strong_nonnormal"
        l = 30;
        m = 20;
        A = diag(-linspace(0.8, 4, l)) + 6 * diag(ones(l - 1, 1), 1);
        B = diag(-linspace(0.6, 3, m)) + 5 * diag(ones(m - 1, 1), 1);
    otherwise
        error("revision:UnknownSensitivityCase", ...
            "Unknown sensitivity case: %s", caseName);
end

rowIndex = (1:l).';
columnIndex = (1:m).';
E = [sin(rowIndex), cos(sqrt(2) * rowIndex)] / sqrt(l);
F = [cos(columnIndex / 2), sin(sqrt(3) * columnIndex)] / sqrt(m);
problem = struct("name", caseName, "A", A, "B", B, ...
    "C", E * F.', "X0", zeros(l, m, "like", A + B(1)), ...
    "t", 0:0.2:2, "seriesTolerance", 1e-10, ...
    "relTol", 1e-11, "absTol", 1e-12, ...
    "forcingRank", 2, "maxSeriesOrder", 50000);
end

function lambda = conjugateSpectrum(n, realStart, realEnd, imagEnd)
half = n / 2;
realPart = linspace(realStart, realEnd, half).';
imagPart = linspace(0.2, imagEnd, half).';
lambda = reshape([realPart + 1i * imagPart, ...
    realPart - 1i * imagPart].', [], 1);
end
