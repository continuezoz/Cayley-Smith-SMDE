function problem = buildScalingCase(caseName)
%BUILDSCALINGCASE Create a frozen deterministic rank-two scaling case.

arguments
    caseName (1,1) string
end

switch caseName
    case "scaling_20x16_r2_T2"
        l = 20;
        m = 16;
    case "scaling_35x28_r2_T2"
        l = 35;
        m = 28;
    case "scaling_55x44_r2_T2"
        l = 55;
        m = 44;
    case "scaling_80x64_r2_T2"
        l = 80;
        m = 64;
    case "scaling_115x92_r2_T2"
        l = 115;
        m = 92;
    case "scaling_160x128_r2_T2"
        l = 160;
        m = 128;
    case "scaling_320x256_r2_T2"
        l = 320;
        m = 256;
    case "scaling_640x512_r2_T2"
        l = 640;
        m = 512;
    otherwise
        error("revision:UnknownScalingCase", ...
            "Unknown scaling case: %s", caseName);
end

rowIndex = (1:l).';
columnIndex = (1:m).';
E = [sin(rowIndex), cos(sqrt(2) * rowIndex)] / sqrt(l);
F = [cos(columnIndex / 2), sin(sqrt(3) * columnIndex)] / sqrt(m);

problem = struct( ...
    "name", caseName, ...
    "A", -gallery("lehmer", l), ...
    "B", -gallery("minij", m), ...
    "C", E * F.', ...
    "X0", zeros(l, m), ...
    "t", 0:0.2:2, ...
    "seriesTolerance", 1e-12, ...
    "relTol", 1e-11, ...
    "absTol", 1e-12, ...
    "forcingRank", 2, ...
    "ebaExpFactors", struct("E", E, "F", F), ...
    "baCsmFactors", struct("E", E, "F", F));
end
