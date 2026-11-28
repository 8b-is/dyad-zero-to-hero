module DyadParser

using ModelingToolkit
using ModelingToolkit: D_nounits as D, t_nounits as t
using Symbolics

export DyadAnalysisAST,
    DyadChildAST,
    DyadComponentAST,
    DyadConnectorAST,
    DyadDiagnostic,
    DyadModuleAST,
    DyadParamAST,
    DyadVarAST,
    compile_dyad_to_mtk,
    emit_rust_fixed_q16_kernel,
    lint_dyad,
    lint_dyad_json,
    load_dyad_with_layout,
    parse_dyad,
    q16_mul_rne,
    q16_shr16_rne,
    reg_abs,
    reg_sign,
    simulate_q16_euler,
    trit_gate

"""
    reg_sign(x, eps=0.05)

Smooth `C^infinity` algebraic approximation `x / sqrt(x^2 + eps^2)` to discontinuous `sign(x)`.
Avoids zero-crossing solver chatter and remains overflow-free under `ForwardDiff.Dual` perturbation.
"""
reg_sign(x, eps=0.05) = x / sqrt(x^2 + eps^2)

"""
    reg_abs(x, eps=0.05)

Smooth strictly convex `C^infinity` approximation `sqrt(x^2 + eps^2) - eps` to `abs(x)`.
Satisfies `reg_abs(0, eps) == 0` and converges uniformly to `|x|` as `eps -> 0`.
"""
reg_abs(x, eps=0.05) = sqrt(x^2 + eps^2) - eps

"""
    trit_gate(x, deadband=0.8, steepness=0.25)

Smooth balanced-ternary regime selector transitioning across `{-1, 0, +1}` with explicit deadband.
"""
trit_gate(x, deadband=0.8, steepness=0.25) =
    0.5 * (tanh((x - deadband) / steepness) + tanh((x + deadband) / steepness))

struct DyadConnectorAST
    name::Symbol
    potentials::Vector{Symbol}
    flows::Vector{Symbol}
    conserves_expr::Union{Nothing,String}
end

struct DyadParamAST
    name::Symbol
    typ::String
    default_expr::Union{Nothing,String}
    is_structural::Bool
end

struct DyadVarAST
    name::Symbol
    typ::String
    default_expr::Union{Nothing,String}
end

struct DyadChildAST
    name::Symbol
    comp_type::Symbol
    overrides::Dict{Symbol,String}
end

struct DyadComponentAST
    name::Symbol
    params::Vector{DyadParamAST}
    vars::Vector{DyadVarAST}
    children::Vector{DyadChildAST}
    initials::Dict{Symbol,String}
    equations::Vector{Tuple{String,String}}
    connects::Vector{Vector{String}}
end

struct DyadAnalysisAST
    name::Symbol
    parent::Symbol
    model_expr::Union{Nothing,String}
    params::Vector{DyadParamAST}
    properties::Dict{Symbol,String}
end

struct DyadModuleAST
    connectors::Vector{DyadConnectorAST}
    components::Vector{DyadComponentAST}
    analyses::Vector{DyadAnalysisAST}
end

struct DyadDiagnostic
    severity::Symbol
    code::String
    subject::Symbol
    message::String
end

function _strip_comment(line::AbstractString)::String
    in_str = false
    escaped = false
    for (idx, ch) in pairs(line)
        if escaped
            escaped = false
            continue
        end
        if ch == '\\'
            escaped = true
        elseif ch == '"'
            in_str = !in_str
        elseif ch == '#' && !in_str
            return strip(line[begin:prevind(line, idx)])
        end
    end
    return String(strip(line))
end

function _strip_trailing_meta(line::AbstractString)::String
    m = match(r"^(.*?)\s*(?:\{\^[^\}]*\}|\[\{.*\}\])\s*$", line)
    return m === nothing ? String(strip(line)) : String(strip(m.captures[1]))
end

function _split_top_commas(s::AbstractString)::Vector{String}
    out = String[]
    depth = 0
    in_str = false
    start = firstindex(s)
    for (idx, ch) in pairs(s)
        if ch == '"'
            in_str = !in_str
        elseif !in_str
            if ch == '(' || ch == '[' || ch == '{'
                depth += 1
            elseif ch == ')' || ch == ']' || ch == '}'
                depth = max(0, depth - 1)
            elseif ch == ',' && depth == 0
                push!(out, String(strip(s[start:prevind(s, idx)])))
                start = nextind(s, idx)
            end
        end
    end
    tail = String(strip(s[start:end]))
    !isempty(tail) && push!(out, tail)
    return out
end

function _parse_overrides(arg_str::AbstractString)::Dict{Symbol,String}
    out = Dict{Symbol,String}()
    isempty(strip(arg_str)) && return out
    for part in _split_top_commas(arg_str)
        m = match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.+)$", part)
        if m !== nothing
            out[Symbol(m.captures[1])] = String(strip(m.captures[2]))
        end
    end
    return out
end

function _split_eq(line::AbstractString)::Union{Nothing,Tuple{String,String}}
    in_str = false
    depth = 0
    for (idx, ch) in pairs(line)
        if ch == '"'
            in_str = !in_str
        elseif !in_str
            if ch == '(' || ch == '['
                depth += 1
            elseif ch == ')' || ch == ']'
                depth = max(0, depth - 1)
            elseif ch == '=' && depth == 0
                nxt = nextind(line, idx)
                prv = idx > firstindex(line) ? prevind(line, idx) : idx
                if (nxt <= lastindex(line) && line[nxt] == '=') ||
                   (idx > firstindex(line) && line[prv] in ('<', '>', '!', '~'))
                    continue
                end
                lhs = String(strip(line[begin:prevind(line, idx)]))
                rhs = String(strip(line[nxt:end]))
                return (lhs, rhs)
            end
        end
    end
    return nothing
end

"""
    parse_dyad(src::AbstractString) -> DyadModuleAST

Parse a clean declarative subset of `.dyad` connectors (including optional `@conserves`),
hierarchical components, and analyses.
"""
function parse_dyad(src::AbstractString)::DyadModuleAST
    connectors = DyadConnectorAST[]
    components = DyadComponentAST[]
    analyses = DyadAnalysisAST[]

    lines = split(src, '\n')
    i = 1
    n = length(lines)
    while i <= n
        raw = _strip_comment(lines[i])
        if isempty(raw) || startswith(raw, '"')
            i += 1
            continue
        end
        if (m = match(r"^connector\s+([A-Za-z_][A-Za-z0-9_]*)\b", raw)) !== nothing
            cname = Symbol(m.captures[1])
            pots = Symbol[]
            flows = Symbol[]
            conserves_expr = nothing
            i += 1
            while i <= n
                ln = _strip_trailing_meta(_strip_comment(lines[i]))
                ln == "end" && break
                if (pm = match(r"^potential\s+([A-Za-z_][A-Za-z0-9_]*)", ln)) !== nothing
                    push!(pots, Symbol(pm.captures[1]))
                elseif (fm = match(r"^flow\s+([A-Za-z_][A-Za-z0-9_]*)", ln)) !== nothing
                    push!(flows, Symbol(fm.captures[1]))
                elseif (cm = match(r"^@conserves\s+(.+)$", ln)) !== nothing
                    conserves_expr = String(strip(cm.captures[1]))
                end
                i += 1
            end
            push!(connectors, DyadConnectorAST(cname, pots, flows, conserves_expr))
        elseif (m = match(r"^component\s+([A-Za-z_][A-Za-z0-9_]*)\b", raw)) !== nothing
            cname = Symbol(m.captures[1])
            params = DyadParamAST[]
            vars = DyadVarAST[]
            children = DyadChildAST[]
            initials = Dict{Symbol,String}()
            eqs = Tuple{String,String}[]
            connects = Vector{String}[]
            section = :decl
            in_meta = false
            meta_depth = 0
            i += 1
            while i <= n
                ln = _strip_trailing_meta(_strip_comment(lines[i]))
                if isempty(ln) || startswith(ln, '"')
                    i += 1
                    continue
                end
                if in_meta
                    meta_depth += count(==('{'), ln) - count(==('}'), ln)
                    meta_depth <= 0 && (in_meta = false)
                    i += 1
                    continue
                end
                if startswith(ln, "metadata")
                    d = count(==('{'), ln) - count(==('}'), ln)
                    if d > 0
                        in_meta = true
                        meta_depth = d
                    end
                    i += 1
                    continue
                end
                ln == "end" && break
                if ln == "relations"
                    section = :rel
                    i += 1
                    continue
                end
                if section == :decl
                    if (pm = match(
                        r"^(structural\s+)?parameter\s+([A-Za-z_][A-Za-z0-9_]*)(?:::([A-Za-z0-9_\.]+))?(?:\s*=\s*(.+))?$",
                        ln,
                    )) !== nothing
                        is_struct = pm.captures[1] !== nothing
                        pname = Symbol(pm.captures[2])
                        ptype = pm.captures[3] === nothing ? "Real" : String(pm.captures[3])
                        def = pm.captures[4] === nothing ? nothing : String(strip(pm.captures[4]))
                        push!(params, DyadParamAST(pname, ptype, def, is_struct))
                    elseif (vm = match(
                        r"^variable\s+([A-Za-z_][A-Za-z0-9_]*)(?:::([A-Za-z0-9_\.]+))?(?:\s*=\s*(.+))?$",
                        ln,
                    )) !== nothing
                        vname = Symbol(vm.captures[1])
                        vtype = vm.captures[2] === nothing ? "Real" : String(vm.captures[2])
                        def = vm.captures[3] === nothing ? nothing : String(strip(vm.captures[3]))
                        push!(vars, DyadVarAST(vname, vtype, def))
                    elseif (cm = match(
                        r"^([A-Za-z_][A-Za-z0-9_]*)\s*=\s*([A-Za-z_][A-Za-z0-9_\.]*)\((.*)\)$",
                        ln,
                    )) !== nothing
                        inst = Symbol(cm.captures[1])
                        ctype = Symbol(split(cm.captures[2], '.')[end])
                        ov = _parse_overrides(cm.captures[3])
                        push!(children, DyadChildAST(inst, ctype, ov))
                    end
                else
                    if (im = match(r"^initial\s+([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.+)$", ln)) !== nothing
                        initials[Symbol(im.captures[1])] = String(strip(im.captures[2]))
                    elseif (km = match(r"^connect\((.+)\)$", ln)) !== nothing
                        push!(connects, _split_top_commas(km.captures[1]))
                    elseif (eq = _split_eq(ln)) !== nothing
                        push!(eqs, eq)
                    end
                end
                i += 1
            end
            push!(
                components,
                DyadComponentAST(cname, params, vars, children, initials, eqs, connects),
            )
        elseif (m = match(r"^analysis\s+([A-Za-z_][A-Za-z0-9_]*)\b", raw)) !== nothing
            aname = Symbol(m.captures[1])
            parent = :TransientAnalysis
            model_expr = nothing
            params = DyadParamAST[]
            props = Dict{Symbol,String}()
            i += 1
            while i <= n
                ln = _strip_trailing_meta(_strip_comment(lines[i]))
                if isempty(ln) || startswith(ln, '"')
                    i += 1
                    continue
                end
                ln == "end" && break
                if (em = match(r"^extends\s+([A-Za-z_][A-Za-z0-9_\.]*)", ln)) !== nothing
                    parent = Symbol(split(em.captures[1], '.')[end])
                elseif (mm = match(r"^model\s*=\s*(.+)$", ln)) !== nothing
                    model_expr = String(strip(mm.captures[1]))
                elseif (pm = match(
                    r"^(structural\s+)?parameter\s+([A-Za-z_][A-Za-z0-9_]*)(?:::([A-Za-z0-9_\.]+))?(?:\s*=\s*(.+))?$",
                    ln,
                )) !== nothing
                    is_struct = pm.captures[1] !== nothing
                    pname = Symbol(pm.captures[2])
                    ptype = pm.captures[3] === nothing ? "Real" : String(pm.captures[3])
                    def = pm.captures[4] === nothing ? nothing : String(strip(pm.captures[4]))
                    push!(params, DyadParamAST(pname, ptype, def, is_struct))
                elseif (eq = _split_eq(ln)) !== nothing
                    props[Symbol(eq[1])] = eq[2]
                end
                i += 1
            end
            push!(analyses, DyadAnalysisAST(aname, parent, model_expr, params, props))
        end
        i += 1
    end
    return DyadModuleAST(connectors, components, analyses)
end

"""
    load_dyad_with_layout(dyad_path::AbstractString) -> NamedTuple

Load a `.dyad` file alongside its optional `<stem>.dyad.layout.json` diagram sidecar (`DIP-008`).
"""
function load_dyad_with_layout(dyad_path::AbstractString)
    src = read(dyad_path, String)
    ast = parse_dyad(src)
    layout_path = dyad_path * ".layout.json"
    layout_json = isfile(layout_path) ? read(layout_path, String) : nothing
    return (ast=ast, diags=lint_dyad(ast), layout_path=isfile(layout_path) ? layout_path : nothing, layout_json=layout_json)
end

"""
    lint_dyad(ast::DyadModuleAST) -> Vector{DyadDiagnostic}

Run DIP-2026 static checks across parsed `.dyad` ASTs:
- `DIP001`: `structural parameter` non-Real/UnionAll risk in inherited `analysis` blocks
- `DIP002`: cyclic self-referential parameter default (`p = p`)
- `DIP003`: discontinuous `sign(...)`, `abs(...)`, `ifelse(...)` alongside `der(...)`
- `DIP004`: unbalanced connector definitions (potential without flow or vice versa)
- `DIP005`: missing `initial` / default on differential state variables, or calibration analyses without stationarity gates
"""
function lint_dyad(ast::DyadModuleAST)::Vector{DyadDiagnostic}
    diags = DyadDiagnostic[]
    for conn in ast.connectors
        if isempty(conn.potentials) || isempty(conn.flows)
            push!(
                diags,
                DyadDiagnostic(
                    :warning,
                    "DIP004",
                    conn.name,
                    "connector `$(conn.name)` should pair at least one `potential` and one `flow` variable",
                ),
            )
        end
    end
    for comp in ast.components
        for p in comp.params
            if p.default_expr !== nothing && strip(p.default_expr) == String(p.name)
                push!(
                    diags,
                    DyadDiagnostic(
                        :error,
                        "DIP002",
                        comp.name,
                        "parameter `$(p.name)` has cyclic self-default `$(p.name) = $(p.default_expr)`",
                    ),
                )
            end
        end
        diff_states = Symbol[]
        for (lhs, rhs) in comp.equations
            combined = lhs * " = " * rhs
            for pat in (r"\bsign\s*\(", r"\babs\s*\(", r"\bifelse\s*\(")
                if occursin(pat, combined)
                    push!(
                        diags,
                        DyadDiagnostic(
                            :warning,
                            "DIP003",
                            comp.name,
                            "discontinuous regime operator in `$(combined)` risks solver chatter; prefer `reg_sign`, `reg_abs`, or `trit_gate`",
                        ),
                    )
                    break
                end
            end
            for dm in eachmatch(r"\bder\(\s*([A-Za-z_][A-Za-z0-9_]*)\s*\)", combined)
                push!(diff_states, Symbol(dm.captures[1]))
            end
        end
        for st in unique(diff_states)
            has_var_def = any(v -> v.name == st && v.default_expr !== nothing, comp.vars)
            if !haskey(comp.initials, st) && !has_var_def
                push!(
                    diags,
                    DyadDiagnostic(
                        :warning,
                        "DIP005",
                        comp.name,
                        "differential state `$(st)` has no `initial $(st) = ...` declaration",
                    ),
                )
            end
        end
    end
    for an in ast.analyses
        for p in an.params
            if p.is_structural && occursin("Timeseries", p.typ)
                push!(
                    diags,
                    DyadDiagnostic(
                        :error,
                        "DIP001",
                        an.name,
                        "structural dataset parameter `$(p.name)::$(p.typ)` must remain structural across `extends $(an.parent)`",
                    ),
                )
            end
        end
        if occursin("Calibration", String(an.parent)) && !haskey(an.properties, :grad_norm_max)
            push!(
                diags,
                DyadDiagnostic(
                    :warning,
                    "DIP005",
                    an.name,
                    "calibration analysis `$(an.name)` omits `grad_norm_max` stationarity acceptance gate",
                ),
            )
        end
    end
    return diags
end

function _escape_json(s::AbstractString)::String
    s = replace(s, "\\" => "\\\\")
    s = replace(s, "\"" => "\\\"")
    s = replace(s, "\n" => "\\n")
    s = replace(s, "\r" => "\\r")
    s = replace(s, "\t" => "\\t")
    return s
end

"""
    lint_dyad_json(ast::DyadModuleAST) -> String

Serialize `lint_dyad(ast)` diagnostics into structured JSON for CI and editor integrations (`DIP-008`).
"""
function lint_dyad_json(ast::DyadModuleAST)::String
    diags = lint_dyad(ast)
    items = map(diags) do d
        "{\"severity\":\"$(_escape_json(String(d.severity)))\",\"code\":\"$(_escape_json(d.code))\",\"subject\":\"$(_escape_json(String(d.subject)))\",\"message\":\"$(_escape_json(d.message))\"}"
    end
    err_count = count(d -> d.severity == :error, diags)
    warn_count = count(d -> d.severity == :warning, diags)
    return "{\"ok\":$(err_count == 0),\"errors\":$(err_count),\"warnings\":$(warn_count),\"diagnostics\":[$(join(items, ","))]}"
end

function _resolve_path(endpoint::AbstractString, env::Dict{Symbol,Any})
    parts = split(strip(endpoint), '.')
    cur = env[Symbol(parts[1])]
    for p in parts[2:end]
        cur = getproperty(cur, Symbol(p))
    end
    return cur
end

function _eval_ast(expr, env::Dict{Symbol,Any})
    if expr isa Number
        return Float64(expr)
    elseif expr isa Symbol
        haskey(env, expr) || error("unknown Dyad symbol: $(expr)")
        return env[expr]
    elseif expr isa Expr
        if expr.head == :. && length(expr.args) == 2 && expr.args[2] isa QuoteNode
            obj = _eval_ast(expr.args[1], env)
            return getproperty(obj, expr.args[2].value)
        elseif expr.head == :call
            op = expr.args[1]
            args = [_eval_ast(a, env) for a in expr.args[2:end]]
            if op == :+
                return length(args) == 1 ? (+args[1]) : +(args...)
            elseif op == :-
                return length(args) == 1 ? (-args[1]) : -(args...)
            elseif op == :*
                return *(args...)
            elseif op == :/
                return args[1] / args[2]
            elseif op == :^
                return args[1]^args[2]
            elseif op == :der
                return D(args[1])
            elseif op == :sin
                return sin(args[1])
            elseif op == :cos
                return cos(args[1])
            elseif op == :tanh
                return tanh(args[1])
            elseif op == :sqrt
                return sqrt(args[1])
            elseif op == :exp
                return exp(args[1])
            elseif op == :log
                return log(args[1])
            elseif op == :abs
                return abs(args[1])
            elseif op == :sign
                return sign(args[1])
            elseif op == :min
                return min(args[1], args[2])
            elseif op == :max
                return max(args[1], args[2])
            elseif op == :reg_sign
                return length(args) == 1 ? reg_sign(args[1]) : reg_sign(args[1], args[2])
            elseif op == :reg_abs
                return length(args) == 1 ? reg_abs(args[1]) : reg_abs(args[1], args[2])
            elseif op == :trit_gate
                if length(args) == 1
                    return trit_gate(args[1])
                elseif length(args) == 2
                    return trit_gate(args[1], args[2])
                else
                    return trit_gate(args[1], args[2], args[3])
                end
            else
                error("unsupported Dyad operator: $(op)")
            end
        end
    end
    error("unsupported Dyad expression AST: $(expr)")
end

@connector function _builtin_connector_system(conn_ast::DyadConnectorAST; name::Symbol)
    var_syms = Num[]
    for pot in conn_ast.potentials
        sym = only(@variables $(pot)(t))
        push!(var_syms, sym)
    end
    for flw in conn_ast.flows
        sym = only(@variables $(flw)(t) [connect = Flow])
        push!(var_syms, sym)
    end
    return System(Equation[], t, var_syms, []; name=name)
end

function _default_connectors()::Dict{Symbol,DyadConnectorAST}
    return Dict(
        :HeatPort => DyadConnectorAST(:HeatPort, [:T], [:Q_flow], "T * Q_flow"),
        :Spline => DyadConnectorAST(:Spline, [:phi], [:tau], "der(phi) * tau"),
        :SplinePort => DyadConnectorAST(:SplinePort, [:omega], [:tau], "omega * tau"),
        :MechShaftPort => DyadConnectorAST(:MechShaftPort, [:omega], [:tau], "omega * tau"),
        :ElectricalPin => DyadConnectorAST(:ElectricalPin, [:v], [:i], "v * i"),
    )
end

function _compile_component_system(
    comp::DyadComponentAST,
    conn_map::Dict{Symbol,DyadConnectorAST},
    comp_map::Dict{Symbol,DyadComponentAST};
    name::Symbol=comp.name,
    param_overrides::Dict{Symbol,String}=Dict{Symbol,String}(),
    parent_env::Dict{Symbol,Any}=Dict{Symbol,Any}(),
    simplify::Bool=true,
)
    env = Dict{Symbol,Any}(:pi => Float64(pi), :t => t)
    param_syms = Num[]
    for p in comp.params
        val = if haskey(param_overrides, p.name)
            ov_str = param_overrides[p.name]
            ov_env = isempty(parent_env) ? env : parent_env
            parsed = Meta.parse(ov_str)
            parsed isa Real ? Float64(parsed) : _eval_ast(parsed, ov_env)
        elseif p.default_expr !== nothing
            _eval_ast(Meta.parse(p.default_expr), env)
        else
            1.0
        end
        ps = only(@parameters $(p.name) = val)
        env[p.name] = ps
        push!(param_syms, ps)
    end

    var_syms = Num[]
    for v in comp.vars
        if haskey(comp.initials, v.name)
            iv = _eval_ast(Meta.parse(comp.initials[v.name]), env)
            vs = only(@variables $(v.name)(t) = iv)
            env[v.name] = vs
            push!(var_syms, vs)
        elseif v.default_expr !== nothing
            iv = _eval_ast(Meta.parse(v.default_expr), env)
            vs = only(@variables $(v.name)(t) = iv)
            env[v.name] = vs
            push!(var_syms, vs)
        else
            vs = only(@variables $(v.name)(t))
            env[v.name] = vs
            push!(var_syms, vs)
        end
    end

    subsystems = System[]
    for ch in comp.children
        if haskey(conn_map, ch.comp_type)
            sub = _builtin_connector_system(conn_map[ch.comp_type]; name=ch.name)
            env[ch.name] = sub
            push!(subsystems, sub)
        elseif haskey(comp_map, ch.comp_type)
            sub = _compile_component_system(
                comp_map[ch.comp_type],
                conn_map,
                comp_map;
                name=ch.name,
                param_overrides=ch.overrides,
                parent_env=env,
                simplify=false,
            )
            env[ch.name] = sub
            push!(subsystems, sub)
        else
            error("unknown child connector/component $(ch.comp_type)")
        end
    end

    eqs = Equation[]
    for cgroup in comp.connects
        ports = [_resolve_path(ep, env) for ep in cgroup]
        push!(eqs, connect(ports...))
    end
    for (lhs_str, rhs_str) in comp.equations
        lhs = _eval_ast(Meta.parse(lhs_str), env)
        rhs = _eval_ast(Meta.parse(rhs_str), env)
        push!(eqs, lhs ~ rhs)
    end

    sys = System(eqs, t, var_syms, param_syms; systems=subsystems, name=name)
    return simplify ? mtkcompile(sys) : sys
end

"""
    compile_dyad_to_mtk(ast::DyadModuleAST, comp_name::Symbol; name::Symbol=comp_name, simplify::Bool=true)

Lower a parsed `.dyad` component (including time `t` and hierarchical child components)
into an `mtkcompile`-ready `ModelingToolkit.System`.
"""
function compile_dyad_to_mtk(
    ast::DyadModuleAST, comp_name::Symbol; name::Symbol=comp_name, simplify::Bool=true
)
    conn_map = _default_connectors()
    for c in ast.connectors
        conn_map[c.name] = c
    end
    comp_map = Dict(c.name => c for c in ast.components)
    haskey(comp_map, comp_name) || error("component $(comp_name) not found in AST")
    return _compile_component_system(
        comp_map[comp_name], conn_map, comp_map; name=name, simplify=simplify
    )
end

function _expr_to_q16_rust(expr, sorted_states::Vector{Symbol}, sorted_params::Vector{Symbol})::String
    if expr isa Integer
        return "($(Int64(expr))i64 << 16)"
    elseif expr isa AbstractFloat
        scaled = round(Int64, Float64(expr) * 65536.0)
        return "$(scaled)i64"
    elseif expr isa Symbol
        s_idx = findfirst(==(expr), sorted_states)
        if s_idx !== nothing
            return "state[$(s_idx - 1)]"
        end
        p_idx = findfirst(==(expr), sorted_params)
        if p_idx !== nothing
            return "params[$(p_idx - 1)]"
        end
        return String(expr)
    elseif expr isa Expr && expr.head == :call
        op = expr.args[1]
        args = expr.args[2:end]
        if op == :+
            return "(" * join([_expr_to_q16_rust(a, sorted_states, sorted_params) for a in args], " + ") * ")"
        elseif op == :-
            if length(args) == 1
                return "(-" * _expr_to_q16_rust(args[1], sorted_states, sorted_params) * ")"
            end
            lhs_r = _strip_outer_parens(_expr_to_q16_rust(args[1], sorted_states, sorted_params))
            rhs_r = _expr_to_q16_rust(args[2], sorted_states, sorted_params)
            # Only wrap top-level +/- on rhs; calls/atoms/literals stay parens-free
            return "($(lhs_r) - $(rhs_r))"
        elseif op == :*
            acc = _strip_outer_parens(_expr_to_q16_rust(args[1], sorted_states, sorted_params))
            for a in args[2:end]
                rhs = _strip_outer_parens(_expr_to_q16_rust(a, sorted_states, sorted_params))
                acc = "q16_mul_rne($(acc), $(rhs))"
            end
            return acc
        elseif op == :/
            num = _expr_to_q16_rust(args[1], sorted_states, sorted_params)
            den = _expr_to_q16_rust(args[2], sorted_states, sorted_params)
            return "((((($num) as i128) << 16) / (if ($den) == 0 { 1i128 } else { ($den) as i128 })) as i64)"
        end
    end
    error("unsupported Q16.16 Rust expression: $(expr)")
end

"""
    q16_shr16_rne(x::Int128) -> Int64

Exact two's-complement round-to-nearest ties-to-even right shift by 16 bits (`Q32.32 -> Q16.16`),
removing negative-direction truncation bias across long zero-float fixed-point integrations.
"""
@inline function q16_shr16_rne(x::Int128)::Int64
    q = x >> 16
    r = x & Int128(0xffff)
    round_up = (r > Int128(0x8000) || (r == Int128(0x8000) && (q & Int128(1)) != 0)) ? Int128(1) : Int128(0)
    return Int64(q + round_up)
end

"""
    q16_mul_rne(a::Int64, b::Int64) -> Int64

Fixed-point `Q16.16 * Q16.16 -> Q16.16` multiply using exact bitwise ties-to-even rounding (`q16_shr16_rne`).
"""
@inline q16_mul_rne(a::Int64, b::Int64)::Int64 = q16_shr16_rne(Int128(a) * Int128(b))

function _strip_outer_parens(s::AbstractString)::String
    str = String(strip(s))
    while startswith(str, "(") && endswith(str, ")") && length(str) >= 2
        depth = 0
        wraps_all = true
        for (i, ch) in pairs(str)
            if ch == '('
                depth += 1
            elseif ch == ')'
                depth -= 1
                if depth == 0 && i < lastindex(str)
                    wraps_all = false
                    break
                end
            end
        end
        wraps_all || break
        str = String(strip(str[nextind(str, firstindex(str)):prevind(str, lastindex(str))]))
    end
    return str
end

"""
    emit_rust_fixed_q16_kernel(ast::DyadModuleAST, comp_name::Symbol; fname::String="dyad_step_q16") -> String

Lower linear/polynomial differential right-hand sides from `.dyad` into a strictly
zero-float `#![deny(clippy::float_arithmetic)]` Q16.16 signed `i64` Rust Euler step kernel.
Uses two-phase simultaneous evaluation (all derivatives evaluated before any state update)
and bitwise round-to-nearest-ties-to-even (`q16_shr16_rne` / `q16_mul_rne`).
"""
function emit_rust_fixed_q16_kernel(
    ast::DyadModuleAST, comp_name::Symbol; fname::String="dyad_step_q16"
)::String
    idx = findfirst(c -> c.name == comp_name, ast.components)
    idx === nothing && error("component $(comp_name) not found in AST")
    comp = ast.components[idx]

    states = sort!([v.name for v in comp.vars])
    params = sort!([p.name for p in comp.params])

    eval_lines = String[]
    update_lines = String[]
    for (lhs, rhs) in comp.equations
        dm = match(r"^der\(\s*([A-Za-z_][A-Za-z0-9_]*)\s*\)$", lhs)
        if dm !== nothing
            st = Symbol(dm.captures[1])
            st_var = "d_$(lowercase(String(st)))"
            s_idx = findfirst(==(st), states) - 1
            rhs_q16 = _strip_outer_parens(_expr_to_q16_rust(Meta.parse(rhs), states, params))
            push!(eval_lines, "    let $(st_var): i64 = $(rhs_q16);")
            push!(update_lines, "    state[$(s_idx)] = state[$(s_idx)].saturating_add(q16_mul_rne($(st_var), dt_q16));")
        end
    end

    state_doc = join(["//   state[$(k - 1)] = $(states[k]) (Q16.16)" for k in eachindex(states)], "\n")
    param_doc = join(["//   params[$(k - 1)] = $(params[k]) (Q16.16)" for k in eachindex(params)], "\n")
    body = join(vcat(eval_lines, update_lines), "\n")

    return """
    // Auto-generated from Dyad component `$(comp_name)` - zero floating-point arithmetic.
    // Compatible with `#![no_std]` and `#![deny(clippy::float_arithmetic)]`.
    // Uses simultaneous two-phase Explicit Euler + ties-to-even Q16.16 shift rounding.
    $(state_doc)
    $(param_doc)
    #[inline]
    pub const fn q16_shr16_rne(x: i128) -> i64 {
        let q: i128 = x >> 16;
        let r: i128 = x & 0xFFFF;
        let round_up: i128 = if r > 0x8000 || (r == 0x8000 && (q & 1) != 0) { 1 } else { 0 };
        (q + round_up) as i64
    }

    #[inline]
    pub const fn q16_mul_rne(a: i64, b: i64) -> i64 {
        q16_shr16_rne((a as i128) * (b as i128))
    }

    #[inline]
    pub fn $(fname)(state: &mut [i64; $(max(1, length(states)))], params: &[i64; $(max(1, length(params)))], dt_q16: i64) {
    $(body)
    }
    """
end

"""
    simulate_q16_euler(rhs_q16_fn, state0, params, dt, steps) -> Vector{Vector{Float64}}

Execute a pure integer `Q16.16` fixed-point Euler integration loop matching the generated
Rust kernel semantics (`q16_mul_rne` ties-to-even, simultaneous state update) for host parity.
"""
function simulate_q16_euler(
    rhs_q16_fn::Function,
    state0::Vector{Float64},
    params::Vector{Float64},
    dt::Float64,
    steps::Int,
)::Vector{Vector{Float64}}
    n = length(state0)
    state_q16 = Vector{Int64}(undef, n)
    @inbounds for j in 1:n
        state_q16[j] = round(Int64, state0[j] * 65536.0)
    end
    params_q16 = Int64[round(Int64, p * 65536.0) for p in params]
    dt_q16 = round(Int64, dt * 65536.0)
    inv_q16 = 1.0 / 65536.0

    traj = Vector{Float64}[Vector{Float64}(undef, n) for _ in 0:steps]
    @inbounds for j in 1:n
        traj[1][j] = state_q16[j] * inv_q16
    end
    @inbounds for k in 1:steps
        d_q16 = rhs_q16_fn(state_q16, params_q16)
        row = traj[k + 1]
        for j in 1:n
            delta = q16_mul_rne(Int64(d_q16[j]), dt_q16)
            state_q16[j] += delta
            row[j] = state_q16[j] * inv_q16
        end
    end
    return traj
end

end # module DyadParser
