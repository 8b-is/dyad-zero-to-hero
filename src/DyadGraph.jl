module DyadGraph

using ..DyadParser:
    DyadAnalysisAST,
    DyadComponentAST,
    DyadConnectorAST,
    DyadModuleAST

export DyadGraphEdge,
    DyadGraphNode,
    DyadSystemGraph,
    build_dyad_graph,
    build_weighted_similarity_graph,
    export_dyad_dot,
    export_dyad_graph_json,
    export_dyad_mermaid,
    export_dyad_svg

struct DyadGraphNode
    id::String
    label::String
    kind::Symbol
    component::Symbol
    layer::Int
end

struct DyadGraphEdge
    src::String
    dst::String
    kind::Symbol
    label::String
end

struct DyadSystemGraph
    name::Symbol
    nodes::Vector{DyadGraphNode}
    edges::Vector{DyadGraphEdge}
    degrees::Vector{Int}
    kappa::Rational{BigInt}
    sccs::Vector{Vector{String}}
    algebraic_loops::Vector{Vector{String}}
    topo_order::Vector{String}
end

const _DYAD_RESERVED = Set{Symbol}([
    :der, :sin, :cos, :tanh, :sqrt, :exp, :log, :abs, :sign, :min, :max,
    :reg_sign, :reg_abs, :trit_gate, :pi, :t, :Real, :Integer, :Boolean, :String,
])

function _collect_expr_refs!(out::Set{String}, expr, valid_names::Set{String})
    if expr isa Symbol
        s = String(expr)
        if !(expr in _DYAD_RESERVED) && (isempty(valid_names) || s in valid_names)
            push!(out, s)
        end
    elseif expr isa Expr
        if expr.head == :. && length(expr.args) == 2 && expr.args[1] isa Symbol && expr.args[2] isa QuoteNode
            dotted = string(expr.args[1], ".", expr.args[2].value)
            if isempty(valid_names) || dotted in valid_names
                push!(out, dotted)
            elseif String(expr.args[1]) in valid_names
                push!(out, String(expr.args[1]))
            end
        elseif expr.head == :call
            op = expr.args[1]
            start_idx = op isa Symbol ? 2 : 1
            for a in expr.args[start_idx:end]
                _collect_expr_refs!(out, a, valid_names)
            end
        else
            for a in expr.args
                _collect_expr_refs!(out, a, valid_names)
            end
        end
    end
    return out
end

function _parse_refs(expr_str::AbstractString, valid_names::Set{String})::Vector{String}
    out = Set{String}()
    parsed = try
        Meta.parse(expr_str)
    catch
        nothing
    end
    parsed !== nothing && _collect_expr_refs!(out, parsed, valid_names)
    return sort!(collect(out))
end

function _tarjan_sccs(node_ids::Vector{String}, adj::Dict{String,Vector{String}})::Vector{Vector{String}}
    index_counter = Ref(0)
    indices = Dict{String,Int}()
    lowlink = Dict{String,Int}()
    on_stack = Set{String}()
    stack = String[]
    sccs = Vector{String}[]

    function strongconnect(v::String)
        idx = (index_counter[] += 1)
        indices[v] = idx
        lowlink[v] = idx
        push!(stack, v)
        push!(on_stack, v)

        for w in get(adj, v, String[])
            if !haskey(indices, w)
                strongconnect(w)
                lowlink[v] = min(lowlink[v], lowlink[w])
            elseif w in on_stack
                lowlink[v] = min(lowlink[v], indices[w])
            end
        end

        if lowlink[v] == indices[v]
            comp = String[]
            while true
                w = pop!(stack)
                delete!(on_stack, w)
                push!(comp, w)
                w == v && break
            end
            sort!(comp)
            push!(sccs, comp)
        end
    end

    for v in node_ids
        !haskey(indices, v) && strongconnect(v)
    end
    return sccs
end

function _compute_layers(node_ids::Vector{String}, edges::Vector{DyadGraphEdge}, kind_map::Dict{String,Symbol})::Dict{String,Int}
    base_layer = Dict{Symbol,Int}(
        :parameter => 0,
        :connector => 1,
        :component => 1,
        :state => 2,
        :variable => 3,
        :equation => 4,
        :analysis => 5,
    )
    layers = Dict{String,Int}(id => get(base_layer, get(kind_map, id, :variable), 2) for id in node_ids)
    # Longest-path relaxation capped cleanly for cyclic graphs
    for _ in 1:min(16, length(node_ids) + 1)
        changed = false
        for e in edges
            cand = layers[e.src] + 1
            if cand > layers[e.dst] && cand <= 6
                layers[e.dst] = cand
                changed = true
            end
        end
        !changed && break
    end
    return layers
end

function _molloy_reed(degrees::Vector{Int})::Rational{BigInt}
    s1 = sum(big(d) for d in degrees; init=big(0))
    s1 == 0 && return big(0) // big(1)
    s2 = sum(big(d)^2 for d in degrees; init=big(0))
    return s2 // s1
end

"""
    build_dyad_graph(ast::DyadModuleAST; root_component=nothing) -> DyadSystemGraph

Extract a deterministic component, connector, equation-variable bipartite graph from a
parsed `.dyad` AST, including exact `Rational{BigInt}` Molloy-Reed percolation kappa,
Tarjan strongly connected components (SCCs), and causal topological ordering.
"""
function build_dyad_graph(
    ast::DyadModuleAST; root_component::Union{Nothing,Symbol}=nothing
)::DyadSystemGraph
    nodes_raw = DyadGraphNode[]
    seen_ids = Set{String}()
    edges = DyadGraphEdge[]
    edge_keys = Set{Tuple{String,String,Symbol}}()

    function add_node!(id::String, label::String, kind::Symbol, comp::Symbol)
        if !(id in seen_ids)
            push!(seen_ids, id)
            push!(nodes_raw, DyadGraphNode(id, label, kind, comp, 0))
        end
    end

    function add_edge!(src::String, dst::String, kind::Symbol, label::String)
        src == dst && return nothing
        key = (src, dst, kind)
        if !(key in edge_keys) && (src in seen_ids) && (dst in seen_ids)
            push!(edge_keys, key)
            push!(edges, DyadGraphEdge(src, dst, kind, label))
        end
    end

    graph_name = root_component !== nothing ? root_component :
        (!isempty(ast.components) ? ast.components[end].name : :DyadModule)

    for conn in ast.connectors
        cid = "conn:$(conn.name)"
        lbl = conn.conserves_expr === nothing ? String(conn.name) : "$(conn.name) [conserves]"
        add_node!(cid, lbl, :connector, conn.name)
    end

    target_comps = if root_component === nothing
        ast.components
    else
        filter(c -> c.name == root_component, ast.components)
    end
    isempty(target_comps) && (target_comps = ast.components)

    state_vars = Set{String}()

    for comp in target_comps
        comp_id = "comp:$(comp.name)"
        add_node!(comp_id, String(comp.name), :component, comp.name)

        # Detect which variables appear inside der(...) anywhere on the LHS (e.g. der(x) or C * der(x))
        diff_vars = Set{Symbol}()
        for (lhs, _) in comp.equations
            for dm in eachmatch(r"\bder\(\s*([A-Za-z_][A-Za-z0-9_]*)\s*\)", lhs)
                push!(diff_vars, Symbol(dm.captures[1]))
            end
        end

        valid_names = Set{String}()
        for p in comp.params
            push!(valid_names, String(p.name))
            pid = "param:$(comp.name).$(p.name)"
            lbl = p.is_structural ? "structural $(p.name)" : String(p.name)
            add_node!(pid, lbl, :parameter, comp.name)
            add_edge!(pid, comp_id, :hierarchy, "param")
        end

        for v in comp.vars
            push!(valid_names, String(v.name))
            is_state = v.name in diff_vars
            vid = is_state ? "state:$(comp.name).$(v.name)" : "var:$(comp.name).$(v.name)"
            is_state && push!(state_vars, vid)
            add_node!(vid, String(v.name), is_state ? :state : :variable, comp.name)
            add_edge!(comp_id, vid, :hierarchy, is_state ? "state" : "var")
        end

        for ch in comp.children
            push!(valid_names, String(ch.name))
            ch_id = "child:$(comp.name).$(ch.name)"
            is_conn_child = any(c -> c.name == ch.comp_type, ast.connectors) ||
                ch.comp_type in (:HeatPort, :Spline, :SplinePort, :MechShaftPort, :ElectricalPin, :InferenceFlowPort, :ThermalPort)
            kind = is_conn_child ? :connector : :component
            add_node!(ch_id, "$(ch.name)::$(ch.comp_type)", kind, comp.name)
            add_edge!(comp_id, ch_id, :hierarchy, "sub")
        end

        # Helper to map identifier name to node id
        function resolve_id(sym_str::String)::Union{Nothing,String}
            for prefix in ("state", "var", "param", "child")
                cand = "$(prefix):$(comp.name).$(sym_str)"
                cand in seen_ids && return cand
            end
            parts = split(sym_str, '.')
            if length(parts) >= 2
                cand = "child:$(comp.name).$(parts[1])"
                cand in seen_ids && return cand
            end
            return nothing
        end

        for cgroup in comp.connects
            if length(cgroup) >= 2
                prev_id = resolve_id(cgroup[1])
                for ep in cgroup[2:end]
                    cur_id = resolve_id(ep)
                    if prev_id !== nothing && cur_id !== nothing
                        add_edge!(prev_id, cur_id, :connect, "$(cgroup[1]) = $(ep)")
                    end
                    prev_id = cur_id
                end
            end
        end

        for (eq_idx, (lhs_str, rhs_str)) in enumerate(comp.equations)
            eq_id = "eq:$(comp.name).eq$(eq_idx)"
            short_lhs = length(lhs_str) > 22 ? first(lhs_str, 19) * "..." : lhs_str
            add_node!(eq_id, "eq$(eq_idx): $(short_lhs)", :equation, comp.name)

            der_matches = collect(eachmatch(r"\bder\(\s*([A-Za-z_][A-Za-z0-9_]*)\s*\)", lhs_str))
            if !isempty(der_matches)
                for dm in der_matches
                    target_id = resolve_id(String(dm.captures[1]))
                    target_id !== nothing && add_edge!(eq_id, target_id, :differentiates, "der")
                end
            else
                lhs_refs = _parse_refs(lhs_str, valid_names)
                for r in lhs_refs
                    rid = resolve_id(r)
                    rid !== nothing && add_edge!(eq_id, rid, :depends_on, "lhs")
                end
            end

            rhs_refs = _parse_refs(rhs_str, valid_names)
            for r in rhs_refs
                rid = resolve_id(r)
                rid !== nothing && add_edge!(rid, eq_id, :depends_on, "rhs")
            end
        end
    end

    for an in ast.analyses
        aid = "analysis:$(an.name)"
        add_node!(aid, "analysis $(an.name)", :analysis, an.name)
        for comp in target_comps
            comp_id = "comp:$(comp.name)"
            if an.model_expr === nothing || occursin(String(comp.name), an.model_expr)
                add_edge!(comp_id, aid, :analyzes, String(an.parent))
            end
        end
    end

    node_ids = [n.id for n in nodes_raw]
    kind_map = Dict(n.id => n.kind for n in nodes_raw)
    adj = Dict{String,Vector{String}}(id => String[] for id in node_ids)
    # Causal equation/variable graph (excluding hierarchy & undirected connector port bindings)
    causal_adj = Dict{String,Vector{String}}(id => String[] for id in node_ids)
    undir_deg = Dict{String,Int}(id => 0 for id in node_ids)
    for e in edges
        push!(adj[e.src], e.dst)
        if e.kind == :depends_on || e.kind == :differentiates
            src_kind = get(kind_map, e.src, :variable)
            dst_kind = get(kind_map, e.dst, :variable)
            if !(src_kind in (:component, :connector, :parameter) || dst_kind in (:component, :connector, :parameter))
                push!(causal_adj[e.src], e.dst)
            end
        end
        undir_deg[e.src] += 1
        undir_deg[e.dst] += 1
    end
    for id in node_ids
        sort!(adj[id])
        sort!(causal_adj[id])
    end

    sccs = _tarjan_sccs(node_ids, causal_adj)
    alg_loops = Vector{String}[]
    for scc in sccs
        if length(scc) > 1 && !any(id -> id in state_vars, scc)
            push!(alg_loops, scc)
        end
    end

    layers = _compute_layers(node_ids, edges, kind_map)
    nodes = [DyadGraphNode(n.id, n.label, n.kind, n.component, layers[n.id]) for n in nodes_raw]
    degrees = [undir_deg[n.id] for n in nodes]
    kappa = _molloy_reed(degrees)

    topo_order = sort(node_ids; by=id -> (layers[id], id))
    return DyadSystemGraph(graph_name, nodes, edges, degrees, kappa, sccs, alg_loops, topo_order)
end

"""
    build_weighted_similarity_graph(name::Symbol, labels::Vector{String}, matrix::Matrix{Float64}; threshold=0.80, node_kind=:component) -> DyadSystemGraph

Build a graph connecting nodes whose undirected pairwise weight meets `threshold`.
"""
function build_weighted_similarity_graph(
    name::Symbol,
    labels::Vector{String},
    matrix::Matrix{Float64};
    threshold::Float64=0.80,
    node_kind::Symbol=:component,
)::DyadSystemGraph
    n = length(labels)
    nodes = DyadGraphNode[]
    edges = DyadGraphEdge[]
    undir_deg = zeros(Int, n)

    for i in 1:n
        layer = mod(i - 1, 4)
        push!(nodes, DyadGraphNode("n:$(i)", labels[i], node_kind, name, layer))
    end

    for i in 1:n, j in (i + 1):n
        w = matrix[i, j]
        if w >= threshold
            push!(edges, DyadGraphEdge("n:$(i)", "n:$(j)", :connect, string(round(w; digits=3))))
            undir_deg[i] += 1
            undir_deg[j] += 1
        end
    end

    node_ids = [nd.id for nd in nodes]
    kappa = _molloy_reed(undir_deg)
    return DyadSystemGraph(name, nodes, edges, undir_deg, kappa, Vector{String}[], Vector{String}[], node_ids)
end

function _esc_json(s::AbstractString)::String
    out = replace(s, "\\" => "\\\\", "\"" => "\\\"", "\n" => "\\n", "\r" => "\\r")
    return out
end

function _esc_xml(s::AbstractString)::String
    s1 = replace(s, "&" => "&amp;", "<" => "&lt;", ">" => "&gt;")
    return replace(s1, "\"" => "&quot;", "'" => "&apos;")
end

"""
    export_dyad_graph_json(g::DyadSystemGraph) -> String

Serialize a `DyadSystemGraph` into deterministic JSON with exact Molloy-Reed kappa and loop metadata.
"""
function export_dyad_graph_json(g::DyadSystemGraph)::String
    nodes_json = join([
        "{\"id\":\"$(_esc_json(n.id))\",\"label\":\"$(_esc_json(n.label))\",\"kind\":\"$(n.kind)\",\"component\":\"$(n.component)\",\"layer\":$(n.layer)}"
        for n in g.nodes
    ], ",")
    edges_json = join([
        "{\"src\":\"$(_esc_json(e.src))\",\"dst\":\"$(_esc_json(e.dst))\",\"kind\":\"$(e.kind)\",\"label\":\"$(_esc_json(e.label))\"}"
        for e in g.edges
    ], ",")
    loops_json = join([
        "[" * join(["\"$(_esc_json(x))\"" for x in loop], ",") * "]"
        for loop in g.algebraic_loops
    ], ",")
    topo_json = join(["\"$(_esc_json(x))\"" for x in g.topo_order], ",")
    kappa_f = Float64(g.kappa)
    return string(
        "{",
        "\"name\":\"$(_esc_json(String(g.name)))\",",
        "\"node_count\":$(length(g.nodes)),",
        "\"edge_count\":$(length(g.edges)),",
        "\"molloy_reed_kappa_num\":\"$(numerator(g.kappa))\",",
        "\"molloy_reed_kappa_den\":\"$(denominator(g.kappa))\",",
        "\"molloy_reed_kappa\":$(round(kappa_f; digits=6)),",
        "\"algebraic_loop_count\":$(length(g.algebraic_loops)),",
        "\"algebraic_loops\":[$(loops_json)],",
        "\"topo_order\":[$(topo_json)],",
        "\"nodes\":[$(nodes_json)],",
        "\"edges\":[$(edges_json)]",
        "}"
    )
end

function _safe_ident(id::AbstractString)::String
    return replace(id, r"[^A-Za-z0-9_]" => "_")
end

"""
    export_dyad_dot(g::DyadSystemGraph) -> String

Render a `DyadSystemGraph` in Graphviz DOT syntax.
"""
function export_dyad_dot(g::DyadSystemGraph)::String
    lines = String[
        "digraph $(_safe_ident(String(g.name))) {",
        "  rankdir=LR;",
        "  node [shape=box, style=rounded];",
    ]
    for n in g.nodes
        push!(lines, "  $(_safe_ident(n.id)) [label=\"$(_esc_json(n.label)) ($(n.kind))\"];")
    end
    for e in g.edges
        push!(lines, "  $(_safe_ident(e.src)) -> $(_safe_ident(e.dst)) [label=\"$(_esc_json(e.label))\"];")
    end
    push!(lines, "}")
    return join(lines, "\n") * "\n"
end

"""
    export_dyad_mermaid(g::DyadSystemGraph) -> String

Render a `DyadSystemGraph` as Mermaid `flowchart LR` with quoted labels and no HTML tags.
"""
function export_dyad_mermaid(g::DyadSystemGraph)::String
    lines = String["flowchart LR"]
    for n in g.nodes
        safe_lbl = replace(n.label, "\"" => "'")
        push!(lines, "  $(_safe_ident(n.id))[\"$(safe_lbl)\"]")
    end
    for e in g.edges
        safe_lbl = replace(e.label, "\"" => "'")
        if isempty(safe_lbl)
            push!(lines, "  $(_safe_ident(e.src)) --> $(_safe_ident(e.dst))")
        else
            push!(lines, "  $(_safe_ident(e.src)) -->|\"$(safe_lbl)\"| $(_safe_ident(e.dst))")
        end
    end
    return join(lines, "\n") * "\n"
end

const _KIND_STYLE = Dict{Symbol,Tuple{String,String,String}}(
    :connector => ("#e0f2fe", "#0284c7", "#0c4a6e"),
    :component => ("#dbeafe", "#1d4ed8", "#1e3a8a"),
    :state => ("#d1fae5", "#059669", "#064e3b"),
    :variable => ("#fef3c7", "#d97706", "#78350f"),
    :parameter => ("#f1f5f9", "#475569", "#1e293b"),
    :equation => ("#ffedd5", "#ea580c", "#7c2d12"),
    :analysis => ("#ccfbf1", "#0d9488", "#134e4a"),
)

"""
    export_dyad_svg(g::DyadSystemGraph; title=String(g.name), subtitle="") -> String

Generate a self-contained, light-theme technical SVG diagram for any `DyadSystemGraph`
with layered columns, curved edges, exact Molloy-Reed kappa banner, and color-coded roles.
"""
function export_dyad_svg(
    g::DyadSystemGraph;
    title::String=String(g.name),
    subtitle::String="",
)::String
    by_layer = Dict{Int,Vector{DyadGraphNode}}()
    for n in g.nodes
        push!(get!(by_layer, n.layer, DyadGraphNode[]), n)
    end
    layers_sorted = sort!(collect(keys(by_layer)))
    isempty(layers_sorted) && (layers_sorted = [0])
    max_per_col = isempty(g.nodes) ? 1 : maximum(length(by_layer[l]) for l in layers_sorted)

    col_w = 240
    box_w = 186
    box_h = 38
    row_gap = 18
    header_h = 78
    footer_h = 44
    pad_x = 36

    width = max(760, 2 * pad_x + length(layers_sorted) * col_w - (col_w - box_w))
    height = max(360, header_h + max_per_col * (box_h + row_gap) + footer_h + 24)

    positions = Dict{String,Tuple{Float64,Float64}}()
    for (col_idx, l) in enumerate(layers_sorted)
        col_nodes = sort(get(by_layer, l, DyadGraphNode[]); by=n -> n.id)
        x = Float64(pad_x + (col_idx - 1) * col_w)
        total_h = length(col_nodes) * box_h + max(0, length(col_nodes) - 1) * row_gap
        start_y = Float64(header_h) + max(16.0, ((height - header_h - footer_h) - total_h) / 2.0)
        for (row_idx, nd) in enumerate(col_nodes)
            y = start_y + (row_idx - 1) * (box_h + row_gap)
            positions[nd.id] = (x, y)
        end
    end

    kappa_str = "$(numerator(g.kappa))/$(denominator(g.kappa)) ($(round(Float64(g.kappa); digits=3)))"
    meta_line = "nodes=$(length(g.nodes)) | edges=$(length(g.edges)) | kappa=$(kappa_str) | algebraic_loops=$(length(g.algebraic_loops))"
    sub_text = isempty(subtitle) ? meta_line : "$(subtitle) | $(meta_line)"

    io = IOBuffer()
    println(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
    println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 $(width) $(height)\" width=\"$(width)\" height=\"$(height)\" font-family=\"ui-sans-serif, -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif\">")
    println(io, "  <defs>")
    println(io, "    <marker id=\"arrow\" viewBox=\"0 0 10 10\" refX=\"9\" refY=\"5\" markerWidth=\"6\" markerHeight=\"6\" orient=\"auto-start-reverse\">")
    println(io, "      <path d=\"M 0 1.5 L 9 5 L 0 8.5 z\" fill=\"#64748b\"/>")
    println(io, "    </marker>")
    println(io, "  </defs>")
    println(io, "  <rect x=\"0\" y=\"0\" width=\"$(width)\" height=\"$(height)\" rx=\"12\" fill=\"#f8fafc\" stroke=\"#cbd5e1\" stroke-width=\"1.5\"/>")
    println(io, "  <rect x=\"0\" y=\"0\" width=\"$(width)\" height=\"$(header_h)\" rx=\"12\" fill=\"#0f172a\"/>")
    println(io, "  <rect x=\"0\" y=\"$(header_h - 14)\" width=\"$(width)\" height=\"14\" fill=\"#0f172a\"/>")
    println(io, "  <text x=\"28\" y=\"33\" font-size=\"18\" font-weight=\"700\" fill=\"#f8fafc\">$(_esc_xml(title))</text>")
    println(io, "  <text x=\"28\" y=\"57\" font-size=\"12\" fill=\"#94a3b8\">$(_esc_xml(sub_text))</text>")

    # Edges behind nodes
    for e in g.edges
        haskey(positions, e.src) && haskey(positions, e.dst) || continue
        (sx, sy) = positions[e.src]
        (dx, dy) = positions[e.dst]
        same_col = abs(sx - dx) < 1.0
        stroke = e.kind == :connect ? "#0284c7" : (e.kind == :differentiates ? "#059669" : "#94a3b8")
        dash = e.kind == :connect ? " stroke-dasharray=\"5,3\"" : ""
        if same_col
            x1 = sx + box_w
            y1 = sy + box_h / 2.0
            x2 = dx + box_w
            y2 = dy + box_h / 2.0
            cx = x1 + 36.0
            println(io, "  <path d=\"M $(x1) $(y1) C $(cx) $(y1), $(cx) $(y2), $(x2) $(y2)\" fill=\"none\" stroke=\"$(stroke)\" stroke-width=\"1.4\"$(dash) marker-end=\"url(#arrow)\"/>")
        else
            dir = dx >= sx ? 1.0 : -1.0
            x1 = dir > 0 ? sx + box_w : sx
            x2 = dir > 0 ? dx : dx + box_w
            y1 = sy + box_h / 2.0
            y2 = dy + box_h / 2.0
            midx = (x1 + x2) / 2.0
            println(io, "  <path d=\"M $(x1) $(y1) C $(midx) $(y1), $(midx) $(y2), $(x2) $(y2)\" fill=\"none\" stroke=\"$(stroke)\" stroke-width=\"1.4\"$(dash) marker-end=\"url(#arrow)\"/>")
        end
    end

    # Nodes
    for nd in g.nodes
        haskey(positions, nd.id) || continue
        (x, y) = positions[nd.id]
        (fill_c, stroke_c, text_c) = get(_KIND_STYLE, nd.kind, ("#ffffff", "#475569", "#0f172a"))
        disp = length(nd.label) > 23 ? first(nd.label, 20) * "..." : nd.label
        println(io, "  <g>")
        println(io, "    <rect x=\"$(x)\" y=\"$(y)\" width=\"$(box_w)\" height=\"$(box_h)\" rx=\"7\" fill=\"$(fill_c)\" stroke=\"$(stroke_c)\" stroke-width=\"1.5\"/>")
        println(io, "    <text x=\"$(x + 10)\" y=\"$(y + 16)\" font-size=\"11\" font-weight=\"600\" fill=\"$(text_c)\">$(_esc_xml(disp))</text>")
        println(io, "    <text x=\"$(x + 10)\" y=\"$(y + 30)\" font-size=\"9.5\" fill=\"$(stroke_c)\">$(_esc_xml(String(nd.kind)))</text>")
        println(io, "  </g>")
    end

    # Legend footer
    fy = height - 28
    legend = [
        ("connector", :connector),
        ("component", :component),
        ("state", :state),
        ("variable", :variable),
        ("parameter", :parameter),
        ("equation", :equation),
    ]
    lx = 28
    for (name, k) in legend
        (fill_c, stroke_c, text_c) = _KIND_STYLE[k]
        println(io, "  <rect x=\"$(lx)\" y=\"$(fy)\" width=\"12\" height=\"12\" rx=\"3\" fill=\"$(fill_c)\" stroke=\"$(stroke_c)\" stroke-width=\"1.2\"/>")
        println(io, "  <text x=\"$(lx + 17)\" y=\"$(fy + 10)\" font-size=\"11\" fill=\"#475569\">$(name)</text>")
        lx += 98
    end
    println(io, "  <text x=\"$(width - 28)\" y=\"$(fy + 10)\" text-anchor=\"end\" font-size=\"10.5\" fill=\"#64748b\">Generated by DyadZeroToHero.jl v0.2.0</text>")
    println(io, "</svg>")
    return String(take!(io))
end

end # module DyadGraph
