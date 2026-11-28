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
    parse_dyad,
    reg_abs,
    reg_sign,
    trit_gate

"""
    reg_sign(x, eps=0.5)

Smooth `C^infinity` replacement for discontinuous `sign(x)` that avoids zero-crossing solver chatter.
"""
reg_sign(x, eps=0.5) = tanh(x / eps)

"""
    reg_abs(x, eps=0.5)

Smooth `C^infinity` replacement for `abs(x)` preserving exact asymptotes for `|x| >> eps`.
"""
reg_abs(x, eps=0.5) = x * tanh(x / eps)

"""
    trit_gate(x, deadband=0.8, steepness=0.25)

Smooth balanced-ternary regime selector transitioning across `{-1, 0, +1}` with configurable deadband.
"""
trit_gate(x, deadband=0.8, steepness=0.25) =
    0.5 * (tanh((x - deadband) / steepness) + tanh((x + deadband) / steepness))

struct DyadConnectorAST
    name::Symbol
    potentials::Vector{Symbol}
    flows::Vector{Symbol}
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

Parse a clean declarative subset of `.dyad` connectors, components, and analyses.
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
            i += 1
            while i <= n
                ln = _strip_trailing_meta(_strip_comment(lines[i]))
                ln == "end" && break
                if (pm = match(r"^potential\s+([A-Za-z_][A-Za-z0-9_]*)", ln)) !== nothing
                    push!(pots, Symbol(pm.captures[1]))
                elseif (fm = match(r"^flow\s+([A-Za-z_][A-Za-z0-9_]*)", ln)) !== nothing
                    push!(flows, Symbol(fm.captures[1]))
                end
                i += 1
            end
            push!(connectors, DyadConnectorAST(cname, pots, flows))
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
                end
                i += 1
            end
            push!(analyses, DyadAnalysisAST(aname, parent, model_expr, params))
        end
        i += 1
    end
    return DyadModuleAST(connectors, components, analyses)
end

"""
    lint_dyad(ast::DyadModuleAST) -> Vector{DyadDiagnostic}

Run DIP-2026 static checks across parsed `.dyad` ASTs:
- `DIP001`: `structural parameter` in analyses (preventing RC2 `UnionAll` symbolic lowering failure `#1958`)
- `DIP003`: discontinuous `sign(...)`, `abs(...)`, `ifelse(...)` in physical equations (suggesting `reg_sign`/`reg_abs`/`trit_gate`)
- `DIP002`: cyclic self-referential parameter default (`p = p`)
- `DIP005`: missing `initial` condition on differentiated state variable
"""
function lint_dyad(ast::DyadModuleAST)::Vector{DyadDiagnostic}
    diags = DyadDiagnostic[]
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
                        "structural dataset parameter `$(p.name)::$(p.typ)` requires structural preservation in IR (Dyad #1958)",
                    ),
                )
            end
        end
    end
    return diags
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

function _builtin_connector_system(conn_ast::DyadConnectorAST; name::Symbol)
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
        :HeatPort => DyadConnectorAST(:HeatPort, [:T], [:Q_flow]),
        :Spline => DyadConnectorAST(:Spline, [:phi], [:tau]),
        :SplinePort => DyadConnectorAST(:SplinePort, [:omega], [:tau]),
        :ElectricalPin => DyadConnectorAST(:ElectricalPin, [:v], [:i]),
    )
end

"""
    compile_dyad_to_mtk(ast::DyadModuleAST, comp_name::Symbol; name::Symbol=comp_name)

Lower a parsed `.dyad` component into an `mtkcompile`-ready `ModelingToolkit.System`.
"""
function compile_dyad_to_mtk(
    ast::DyadModuleAST, comp_name::Symbol; name::Symbol=comp_name
)
    idx = findfirst(c -> c.name == comp_name, ast.components)
    idx === nothing && error("component $(comp_name) not found in AST")
    comp = ast.components[idx]

    conn_map = _default_connectors()
    for c in ast.connectors
        conn_map[c.name] = c
    end

    env = Dict{Symbol,Any}(:pi => Float64(pi))
    param_syms = Any[]
    for p in comp.params
        val = p.default_expr === nothing ? 1.0 : parse(Float64, p.default_expr)
        ps = only(@parameters $(p.name) = val)
        env[p.name] = ps
        push!(param_syms, ps)
    end

    var_syms = Any[]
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
        haskey(conn_map, ch.comp_type) || error("unknown child connector/component $(ch.comp_type)")
        sub = _builtin_connector_system(conn_map[ch.comp_type]; name=ch.name)
        env[ch.name] = sub
        push!(subsystems, sub)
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
    return mtkcompile(sys)
end

function _expr_to_q16_rust(expr, state_set::Set{Symbol}, param_set::Set{Symbol})::String
    if expr isa Integer
        return "($(Int64(expr))i64 << 16)"
    elseif expr isa AbstractFloat
        scaled = round(Int64, Float64(expr) * 65536.0)
        return "$(scaled)i64"
    elseif expr isa Symbol
        if expr in state_set
            return "state[$(findfirst(==(expr), sort!(collect(state_set))) - 1)]"
        elseif expr in param_set
            return "params[$(findfirst(==(expr), sort!(collect(param_set))) - 1)]"
        end
        return String(expr)
    elseif expr isa Expr && expr.head == :call
        op = expr.args[1]
        args = expr.args[2:end]
        if op == :+
            return "(" * join([_expr_to_q16_rust(a, state_set, param_set) for a in args], " + ") * ")"
        elseif op == :-
            if length(args) == 1
                return "(-" * _expr_to_q16_rust(args[1], state_set, param_set) * ")"
            end
            return "(" * _expr_to_q16_rust(args[1], state_set, param_set) * " - " *
                   _expr_to_q16_rust(args[2], state_set, param_set) * ")"
        elseif op == :*
            acc = _expr_to_q16_rust(args[1], state_set, param_set)
            for a in args[2:end]
                rhs = _expr_to_q16_rust(a, state_set, param_set)
                acc = "((((($acc) as i128) * (($rhs) as i128)) >> 16) as i64)"
            end
            return acc
        elseif op == :/
            num = _expr_to_q16_rust(args[1], state_set, param_set)
            den = _expr_to_q16_rust(args[2], state_set, param_set)
            return "((((($num) as i128) << 16) / (($den) as i128).max(1)) as i64)"
        end
    end
    error("unsupported Q16.16 Rust expression: $(expr)")
end

"""
    emit_rust_fixed_q16_kernel(ast::DyadModuleAST, comp_name::Symbol; fname::String="dyad_step_q16") -> String

Lower linear/polynomial differential right-hand sides from `.dyad` into a strictly
zero-float `#![deny(clippy::float_arithmetic)]` Q16.16 signed `i64` Rust Euler step kernel.
"""
function emit_rust_fixed_q16_kernel(
    ast::DyadModuleAST, comp_name::Symbol; fname::String="dyad_step_q16"
)::String
    idx = findfirst(c -> c.name == comp_name, ast.components)
    idx === nothing && error("component $(comp_name) not found in AST")
    comp = ast.components[idx]

    states = sort!([v.name for v in comp.vars])
    params = sort!([p.name for p in comp.params])
    state_set = Set(states)
    param_set = Set(params)

    der_lines = String[]
    for (lhs, rhs) in comp.equations
        dm = match(r"^der\(\s*([A-Za-z_][A-Za-z0-9_]*)\s*\)$", lhs)
        if dm !== nothing
            st = Symbol(dm.captures[1])
            s_idx = findfirst(==(st), states) - 1
            rhs_q16 = _expr_to_q16_rust(Meta.parse(rhs), state_set, param_set)
            push!(
                der_lines,
                "    let d_$(st): i64 = $(rhs_q16);\n" *
                "    state[$(s_idx)] = state[$(s_idx)].saturating_add((((d_$(st) as i128) * (dt_q16 as i128)) >> 16) as i64);",
            )
        end
    end

    state_doc = join(["//   state[$(k - 1)] = $(states[k]) (Q16.16)" for k in eachindex(states)], "\n")
    param_doc = join(["//   params[$(k - 1)] = $(params[k]) (Q16.16)" for k in eachindex(params)], "\n")
    body = join(der_lines, "\n")

    return """
    // Auto-generated from Dyad component `$(comp_name)` — zero floating-point arithmetic.
    // Compatible with `#![deny(clippy::float_arithmetic)]` (`dyad-mapping` Unit A).
    $(state_doc)
    $(param_doc)
    #[inline]
    pub fn $(fname)(state: &mut [i64; $(max(1, length(states)))], params: &[i64; $(max(1, length(params)))], dt_q16: i64) {
    $(body)
    }
    """
end

end # module DyadParser
