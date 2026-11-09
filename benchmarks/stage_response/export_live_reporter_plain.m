function export_live_reporter_plain(source_root, destination)
% Export only pinned untreated NG graph objects to plain MATLAB v7 structures.
% PREPARED, NOT EXECUTED here: requires MATLAB with graph/table support and JVM.
% source_root is live-reporter-qualification-v1/source.
% destination must not exist. Never executes the authors' helper scripts.
assert(~isfolder(destination) && ~isfile(destination), 'Destination exists');
manifest = jsondecode(fileread(fullfile(fileparts(source_root), 'download_manifest.json')));
selected = manifest.files(arrayfun(@(x) ~isempty(regexp(x.path, '^data/NG-\d+_.*\.mat$', 'once')), manifest.files));
assert(numel(selected) == 9, 'Expected exactly nine untreated files');
mkdir(destination);
for k = 1:numel(selected)
    item = selected(k);
    path = fullfile(source_root, item.path);
    source_hash = hashfile(path);
    assert(strcmp(source_hash, item.sha256), 'Source hash mismatch');
    S = load(path);
    assert(isfield(S, 'G_based_on_nn') && isa(S.G_based_on_nn, 'graph'), 'Expected graph');
    G = S.G_based_on_nn;
    assert(ismember('Name', G.Nodes.Properties.VariableNames), 'Missing node names');
    payload = struct();
    payload.schema_version = 1;
    payload.source_file = item.path;
    payload.source_sha256 = source_hash;
    payload.source_graph_class = class(G);
    payload.index_base = 1;
    payload.node_count = numnodes(G);
    payload.edge_count = numedges(G);
    payload.nodes = plain_table(G.Nodes);
    payload.edges = plain_table(G.Edges);
    ends = G.Edges.EndNodes;
    if isnumeric(ends)
        edge_index = ends;
    else
        [found, edge_index] = ismember(ends, G.Nodes.Name);
        assert(all(found(:)), 'Unresolved edge name');
    end
    assert(size(edge_index,2) == 2 && all(edge_index(:)>=1) && all(edge_index(:)<=numnodes(G)), 'Invalid endpoints');
    payload.edge_index = double(edge_index);
    payload.node_column_classes = cellfun(@(n) class(G.Nodes.(n)), G.Nodes.Properties.VariableNames, 'UniformOutput', false);
    payload.node_column_names = G.Nodes.Properties.VariableNames;
    payload.edge_column_classes = cellfun(@(n) class(G.Edges.(n)), G.Edges.Properties.VariableNames, 'UniformOutput', false);
    payload.edge_column_names = G.Edges.Properties.VariableNames;
    payload.native_sampling_status = 'unverified; all stored node columns preserved';
    [~, stem] = fileparts(path);
    output = fullfile(destination, [stem '_plain.mat']);
    assert(~isfile(output), 'Refusing overwrite');
    save(output, '-struct', 'payload', '-v7');
    recovered = load(output);
    assert(isequaln(payload, recovered), 'Plain export round-trip failed');
    assert(strcmp(hashfile(path), source_hash), 'Source changed');
end
fprintf('Exported %d untreated graphs. Native sampling and scientific qualification remain pending.\n', numel(selected));
end

function out = plain_table(T)
out = struct();
for j = 1:numel(T.Properties.VariableNames)
    name = T.Properties.VariableNames{j};
    value = T.(name);
    if isnumeric(value) || islogical(value) || ischar(value)
        out.(name) = value;
    elseif isstring(value)
        assert(~any(ismissing(value(:))), 'Missing string requires explicit handling');
        out.(name) = cellstr(value);
    elseif iscell(value) && all(cellfun(@(x) ischar(x) || isnumeric(x) || islogical(x), value(:)))
        out.(name) = value;
    else
        error('Unsupported column %s of class %s; refusing lossy export', name, class(value));
    end
end
end

function hash = hashfile(path)
fid = fopen(path, 'rb');
assert(fid>=0, 'Cannot read file');
cleanup = onCleanup(@() fclose(fid));
bytes = fread(fid, Inf, '*uint8');
md = java.security.MessageDigest.getInstance('SHA-256');
md.update(bytes);
hash = lower(reshape(dec2hex(typecast(md.digest(), 'uint8'),2).',1,[]));
end
