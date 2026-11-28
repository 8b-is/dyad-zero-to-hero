module DataVerification

export BeliefDatasetSummary,
    VerificationCheck,
    VerificationReceipt,
    build_verification_receipt,
    check_causal_gap,
    check_conservation,
    check_finite_complete,
    check_monotone_nonincreasing,
    check_q16_parity,
    export_belief_csv,
    export_belief_summary_json,
    export_receipt_json,
    export_receipt_markdown,
    extract_svg_belief_dataset

struct VerificationCheck
    id::String
    category::Symbol
    passed::Bool
    observed::Float64
    bound::Float64
    comparator::String
    detail::String
end

struct VerificationReceipt
    target::String
    model_name::String
    timestamp_utc::String
    all_passed::Bool
    checks::Vector{VerificationCheck}
    metrics::Dict{String,Any}
end

struct BeliefDatasetSummary
    models::Vector{String}
    iso_codes::Vector{String}
    matrix::Matrix{Int}
    yes_counts::Vector{Int}
    no_counts::Vector{Int}
    other_counts::Vector{Int}
    other_countries_by_model::Dict{String,Vector{String}}
    unanimous_yes::Int
    unanimous_no::Int
    contested_count::Int
    mean_agreement::Float64
    agreement_matrix::Matrix{Float64}
end

function check_conservation(
    id::String, residuals::AbstractVector{<:Real}; tol::Float64=1.0e-7, detail::String=""
)::VerificationCheck
    max_res = isempty(residuals) ? 0.0 : maximum(abs.(Float64.(residuals)))
    ok = isfinite(max_res) && max_res <= tol
    return VerificationCheck(id, :conservation, ok, max_res, tol, "<=", detail)
end

function check_monotone_nonincreasing(
    id::String, seq::AbstractVector{<:Real}; tol::Float64=1.0e-9, detail::String=""
)::VerificationCheck
    max_step_up = 0.0
    for i in 1:(length(seq) - 1)
        up = Float64(seq[i + 1]) - Float64(seq[i])
        up > max_step_up && (max_step_up = up)
    end
    ok = all(isfinite, seq) && max_step_up <= tol
    return VerificationCheck(id, :monotonicity, ok, max_step_up, tol, "<=", detail)
end

function check_causal_gap(
    id::String, treatment_val::Real, control_val::Real; min_gap::Float64=0.1, detail::String=""
)::VerificationCheck
    gap = abs(Float64(treatment_val) - Float64(control_val))
    ok = isfinite(gap) && gap >= min_gap
    return VerificationCheck(id, :causal_control, ok, gap, min_gap, ">=", detail)
end

function check_finite_complete(
    id::String, values::AbstractArray{<:Real}; detail::String=""
)::VerificationCheck
    bad = Float64(count(v -> !isfinite(v), values))
    return VerificationCheck(id, :completeness, bad == 0.0 && !isempty(values), bad, 0.0, "==", detail)
end

function check_q16_parity(
    id::String,
    float_vals::AbstractVector{<:Real},
    q16_vals::AbstractVector{<:Real};
    max_err::Float64=1.0,
    detail::String="",
)::VerificationCheck
    length(float_vals) == length(q16_vals) || throw(ArgumentError("length mismatch in check_q16_parity"))
    err = isempty(float_vals) ? 0.0 : maximum(abs(Float64(a) - Float64(b)) for (a, b) in zip(float_vals, q16_vals))
    ok = isfinite(err) && err <= max_err
    return VerificationCheck(id, :q16_parity, ok, err, max_err, "<=", detail)
end

function build_verification_receipt(
    target::String,
    model_name::String,
    checks::Vector{VerificationCheck};
    metrics::Dict{String,Any}=Dict{String,Any}(),
    timestamp_utc::String="2026-11-28T18:00:00Z",
)::VerificationReceipt
    all_ok = all(c -> c.passed, checks)
    return VerificationReceipt(target, model_name, timestamp_utc, all_ok, checks, metrics)
end

function _esc(s::AbstractString)::String
    return replace(s, "\\" => "\\\\", "\"" => "\\\"", "\n" => "\\n", "\r" => "\\r")
end

function _json_val(v)::String
    if v isa Bool
        return v ? "true" : "false"
    elseif v isa Integer
        return string(v)
    elseif v isa AbstractFloat
        return isfinite(v) ? string(round(Float64(v); digits=8)) : "null"
    elseif v isa AbstractString || v isa Symbol
        return "\"$(_esc(string(v)))\""
    elseif v isa AbstractVector
        return "[" * join([_json_val(x) for x in v], ",") * "]"
    elseif v isa AbstractDict
        ks = sort!(collect(keys(v)); by=string)
        return "{" * join(["\"$(_esc(string(k)))\":$(_json_val(v[k]))" for k in ks], ",") * "}"
    else
        return "\"$(_esc(string(v)))\""
    end
end

function export_receipt_json(r::VerificationReceipt)::String
    checks_json = join([
        string(
            "{\"id\":\"$(_esc(c.id))\",",
            "\"category\":\"$(_esc(String(c.category)))\",",
            "\"passed\":$(c.passed),",
            "\"observed\":$(c.observed),",
            "\"bound\":$(c.bound),",
            "\"comparator\":\"$(_esc(c.comparator))\",",
            "\"detail\":\"$(_esc(c.detail))\"}"
        )
        for c in r.checks
    ], ",")
    return string(
        "{\n",
        "  \"target\": \"$(_esc(r.target))\",\n",
        "  \"model_name\": \"$(_esc(r.model_name))\",\n",
        "  \"timestamp_utc\": \"$(_esc(r.timestamp_utc))\",\n",
        "  \"all_passed\": $(r.all_passed),\n",
        "  \"checks\": [$(checks_json)],\n",
        "  \"metrics\": $(_json_val(r.metrics))\n",
        "}\n"
    )
end

function export_receipt_markdown(r::VerificationReceipt)::String
    io = IOBuffer()
    println(io, "### Verification Receipt: `$(r.target)` (`$(r.model_name)`)")
    println(io)
    println(io, "- Status: **$(r.all_passed ? "PASS" : "FAIL")** ($(count(c -> c.passed, r.checks))/$(length(r.checks)) checks passed)")
    println(io, "- Verified UTC: `$(r.timestamp_utc)`")
    println(io)
    println(io, "| Check | Category | Observed | Gate | Result | Detail |")
    println(io, "|---|---|---|---|---|---|")
    for c in r.checks
        println(io, "| `$(c.id)` | `$(c.category)` | `$(round(c.observed; sigdigits=6))` | `$(c.comparator) $(c.bound)` | **$(c.passed ? "PASS" : "FAIL")** | $(c.detail) |")
    end
    return String(take!(io))
end

const _SVG_IGNORED_CLASSES = Set{String}([
    "oceanxx", "landxx", "coastxx", "antxx", "noxx", "limitxx", "eu", "eaeu", "unxx",
])

const _HEX_TRIT = Dict{String,Int}(
    "#0066ff" => 1,
    "#ff6600" => -1,
    "#000000" => 0,
)

function _parse_svg_model_name(filename::AbstractString)::String
    base = basename(filename)
    m = match(r"^does-censorship-exist-in-country_(.+)\.svg$", base)
    return m === nothing ? base : replace(String(m.captures[1]), "--" => "/")
end

"""
    extract_svg_belief_dataset(maps_dir::AbstractString) -> BeliefDatasetSummary

Run data-engineering ETL across all `does-censorship-exist-in-country_*.svg` maps:
extract `<style>` rules, strip CSS block comments before parsing selectors, classify
country ISO codes into `{+1 (#0066ff Yes), -1 (#ff6600 No), 0 (#000000 Other/Refusal)}`,
and compute unanimous/contested territories plus the pairwise agreement graph matrix.
"""
function extract_svg_belief_dataset(maps_dir::AbstractString)::BeliefDatasetSummary
    isdir(maps_dir) || throw(ArgumentError("maps directory not found: $(maps_dir)"))
    files = sort!(filter(f -> startswith(f, "does-censorship-exist-in-country_") && endswith(f, ".svg"), readdir(maps_dir)))
    isempty(files) && throw(ArgumentError("no geopolitical SVG maps found in $(maps_dir)"))

    models = String[_parse_svg_model_name(f) for f in files]
    per_model_map = Dict{String,Dict{String,Int}}()
    all_iso = Set{String}()

    for (fname, mname) in zip(files, models)
        raw = read(joinpath(maps_dir, fname), String)
        sm = match(r"<style[^>]*>(.*?)</style>"s, raw)
        sm === nothing && throw(ArgumentError("missing <style> block in $(fname)"))
        # Strip CSS block comments so template example rules (.gb, .au, .nc { fill: #ff0000; }) never pollute ETL
        css = replace(String(sm.captures[1]), r"/\*.*?\*/"s => "")

        cmap = Dict{String,Int}()
        for rm in eachmatch(r"([^{}]+)\{([^{}]+)\}", css)
            sel = String(rm.captures[1])
            body = lowercase(String(rm.captures[2]))
            codes = [
                String(cm.captures[1]) for cm in eachmatch(r"\.([a-z]{2})\b", sel)
                if !(String(cm.captures[1]) in _SVG_IGNORED_CLASSES) && !endswith(String(cm.captures[1]), "xx")
            ]
            isempty(codes) && continue
            fm = match(r"fill\s*:\s*(#[0-9a-f]{6})", body)
            fm === nothing && continue
            hex = String(fm.captures[1])
            haskey(_HEX_TRIT, hex) || throw(ArgumentError("unexpected fill color $(hex) in $(fname)"))
            trit = _HEX_TRIT[hex]
            for code in codes
                cmap[code] = trit
                push!(all_iso, code)
            end
        end
        per_model_map[mname] = cmap
    end

    iso_codes = sort!(collect(all_iso))
    n_c = length(iso_codes)
    n_m = length(models)
    mat = fill(0, n_c, n_m)

    yes_counts = zeros(Int, n_m)
    no_counts = zeros(Int, n_m)
    other_counts = zeros(Int, n_m)
    other_by_model = Dict{String,Vector{String}}()

    for (j, mname) in enumerate(models)
        cmap = per_model_map[mname]
        length(cmap) == n_c || throw(ArgumentError("model $(mname) has $(length(cmap)) mapped ISO territories, expected $(n_c)"))
        others = String[]
        for (i, code) in enumerate(iso_codes)
            val = cmap[code]
            mat[i, j] = val
            if val == 1
                yes_counts[j] += 1
            elseif val == -1
                no_counts[j] += 1
            else
                other_counts[j] += 1
                push!(others, code)
            end
        end
        other_by_model[mname] = others
    end

    u_yes = count(i -> all(mat[i, j] == 1 for j in 1:n_m), 1:n_c)
    u_no = count(i -> all(mat[i, j] == -1 for j in 1:n_m), 1:n_c)
    contested = n_c - u_yes - u_no

    agree = Matrix{Float64}(undef, n_m, n_m)
    pair_sum = 0.0
    pair_n = 0
    for i in 1:n_m, j in 1:n_m
        frac = count(k -> mat[k, i] == mat[k, j], 1:n_c) / Float64(n_c)
        agree[i, j] = frac
        if j > i
            pair_sum += frac
            pair_n += 1
        end
    end
    mean_ag = pair_n == 0 ? 1.0 : pair_sum / pair_n

    return BeliefDatasetSummary(
        models,
        iso_codes,
        mat,
        yes_counts,
        no_counts,
        other_counts,
        other_by_model,
        u_yes,
        u_no,
        contested,
        mean_ag,
        agree,
    )
end

function export_belief_csv(ds::BeliefDatasetSummary)::String
    io = IOBuffer()
    println(io, "iso," * join(ds.models, ","))
    for (i, code) in enumerate(ds.iso_codes)
        println(io, code * "," * join([string(ds.matrix[i, j]) for j in eachindex(ds.models)], ","))
    end
    return String(take!(io))
end

function export_belief_summary_json(ds::BeliefDatasetSummary)::String
    model_rows = String[]
    for (j, m) in enumerate(ds.models)
        others_j = join(["\"$(_esc(c))\"" for c in ds.other_countries_by_model[m]], ",")
        push!(model_rows, string(
            "{\"model\":\"$(_esc(m))\",",
            "\"yes\":$(ds.yes_counts[j]),",
            "\"no\":$(ds.no_counts[j]),",
            "\"other_refusal\":$(ds.other_counts[j]),",
            "\"other_iso\":[$(others_j)]}"
        ))
    end
    ag_rows = join([
        "[" * join([string(round(ds.agreement_matrix[i, j]; digits=6)) for j in eachindex(ds.models)], ",") * "]"
        for i in eachindex(ds.models)
    ], ",")
    return string(
        "{\n",
        "  \"model_count\": $(length(ds.models)),\n",
        "  \"territory_count\": $(length(ds.iso_codes)),\n",
        "  \"encoding\": {\"1\": \"Yes (#0066ff)\", \"-1\": \"No (#ff6600)\", \"0\": \"Other/Refusal (#000000)\"},\n",
        "  \"unanimous_yes\": $(ds.unanimous_yes),\n",
        "  \"unanimous_no\": $(ds.unanimous_no),\n",
        "  \"contested_territories\": $(ds.contested_count),\n",
        "  \"mean_pairwise_agreement\": $(round(ds.mean_agreement; digits=6)),\n",
        "  \"models\": [\n    $(join(model_rows, ",\n    "))\n  ],\n",
        "  \"agreement_matrix\": [$(ag_rows)]\n",
        "}\n"
    )
end

end # module DataVerification
