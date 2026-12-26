function problem = buildBoundaryCase(caseName)
%BUILDBOUNDARYCASE Create deterministic stability/separation diagnostics.

arguments
    caseName (1,1) string
end

l = 20;
m = 16;
switch caseName
    case "boundary_near_marginal_1e_1"
        problem = nearMarginalProblem(l, m, 1e-1, caseName);
    case "boundary_near_marginal_1e_2"
        problem = nearMarginalProblem(l, m, 1e-2, caseName);
    case "boundary_near_marginal_1e_3"
        problem = nearMarginalProblem(l, m, 1e-3, caseName);
    case "boundary_near_marginal_1e_4"
        problem = nearMarginalProblem(l, m, 1e-4, caseName);
    case "boundary_small_sep_1e_1"
        problem = smallSeparationProblem(l, m, 1e-1, caseName);
    case "boundary_small_sep_1e_2"
        problem = smallSeparationProblem(l, m, 1e-2, caseName);
    case "boundary_small_sep_1e_3"
        problem = smallSeparationProblem(l, m, 1e-3, caseName);
    case "boundary_small_sep_1e_4"
        problem = smallSeparationProblem(l, m, 1e-4, caseName);
    case "boundary_unstable_component"
        problem = unstableProblem(l, m, 0.1, caseName, ...
            "component-unstable-operator-stable");
    case "boundary_unstable_operator"
        problem = unstableProblem(l, m, 0.75, caseName, ...
            "component-and-operator-unstable");
    otherwise
        error("revision:UnknownBoundaryCase", ...
            "Unknown boundary case: %s", caseName);
end

rowIndex = (1:l).';
columnIndex = (1:m).';
E = [sin(rowIndex), cos(sqrt(2) * rowIndex)] / sqrt(l);
F = [cos(columnIndex / 2), sin(sqrt(3) * columnIndex)] / sqrt(m);
problem.C = E * F.';
problem.X0 = zeros(l, m, "like", problem.A + problem.B(1));
problem.t = 0:0.2:2;
problem.seriesTolerance = 1e-10;
problem.relTol = 1e-11;
problem.absTol = 1e-12;
problem.forcingRank = 2;
problem.maxSeriesOrder = 50000;
end

function problem = nearMarginalProblem(l, m, delta, caseName)
A = diag(-linspace(delta, 1, l));
B = diag(-linspace(2 * delta, 1.2, m));
problem = baseProblem(caseName, "near-marginal-real", delta, A, B);
end

function problem = smallSeparationProblem(l, m, delta, caseName)
sharedFrequencies = linspace(0.5, 4, m).';
extraFrequencies = linspace(4.25, 5, l - m).';
lambdaA = -delta + 1i * [sharedFrequencies; extraFrequencies];
lambdaB = -delta - 1i * sharedFrequencies;
problem = baseProblem(caseName, "small-separation-complex", delta, ...
    diag(lambdaA), diag(lambdaB));
end

function problem = unstableProblem(l, m, unstableEigenvalue, caseName, family)
lambdaA = [unstableEigenvalue; -linspace(0.2, 1.2, l - 1).'];
lambdaB = -linspace(0.5, 1.5, m).';
problem = baseProblem(caseName, family, unstableEigenvalue, ...
    diag(lambdaA), diag(lambdaB));
end

function problem = baseProblem(caseName, family, severity, A, B)
problem = struct("name", caseName, "boundaryFamily", family, ...
    "severity", severity, "A", A, "B", B);
end
