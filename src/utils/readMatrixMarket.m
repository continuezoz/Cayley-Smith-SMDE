function [matrix, metadata] = readMatrixMarket(filePath)
%READMATRIXMARKET Read the coordinate real Matrix Market files used here.

arguments
    filePath (1,1) string
end

fileId = fopen(filePath, "r");
if fileId < 0
    error("revision:MatrixMarketMissing", ...
        "Matrix Market file not found: %s", filePath);
end
cleanup = onCleanup(@() fclose(fileId));

header = strtrim(string(fgetl(fileId)));
tokens = split(header);
if numel(tokens) < 5 || ~strcmpi(tokens(1), "%%MatrixMarket") || ...
        ~strcmpi(tokens(2), "matrix") || ~strcmpi(tokens(3), "coordinate") || ...
        ~strcmpi(tokens(4), "real")
    error("revision:UnsupportedMatrixMarket", ...
        "Only coordinate real Matrix Market files are supported: %s", filePath);
end
symmetry = lower(tokens(5));
if ~ismember(symmetry, ["general", "symmetric"])
    error("revision:UnsupportedMatrixMarket", ...
        "Unsupported Matrix Market symmetry '%s': %s", symmetry, filePath);
end

sizeLine = string(fgetl(fileId));
while startsWith(strtrim(sizeLine), "%")
    sizeLine = string(fgetl(fileId));
end
dimensions = sscanf(sizeLine, "%d %d %d");
if numel(dimensions) ~= 3
    error("revision:InvalidMatrixMarket", ...
        "Invalid Matrix Market size line: %s", filePath);
end
rows = dimensions(1);
columns = dimensions(2);
storedEntries = dimensions(3);

data = textscan(fileId, "%f %f %f", storedEntries, ...
    "CollectOutput", true, "CommentStyle", "%");
triplets = data{1};
if size(triplets, 1) ~= storedEntries
    error("revision:InvalidMatrixMarket", ...
        "Expected %d entries but read %d: %s", ...
        storedEntries, size(triplets, 1), filePath);
end

matrix = sparse(triplets(:, 1), triplets(:, 2), triplets(:, 3), rows, columns);
if symmetry == "symmetric"
    matrix = matrix + matrix.' - spdiags(diag(matrix), 0, rows, columns);
end

metadata = struct( ...
    "path", filePath, ...
    "rows", rows, ...
    "columns", columns, ...
    "storedEntries", storedEntries, ...
    "finalEntries", nnz(matrix), ...
    "representation", "coordinate", ...
    "field", "real", ...
    "symmetry", symmetry);
end
