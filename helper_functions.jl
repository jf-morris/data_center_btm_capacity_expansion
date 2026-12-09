##############################
#
# 15.S09 Final Project
# 
# December 2026 | jfmorris + claude
# 
# Helper Functions
# 
##############################

### Define All Functions

function read_data(inputdir)
    ### Read Regions (Make case for single-region modeling)
    df_regions = CSV.read(inputdir*"regions.csv", DataFrame)
    R = nrow(df_regions)
    l_regions = df_regions.region
    d_idx_to_region = Dict(zip(df_regions.Zone, df_regions.region))
    d_region_to_idx = Dict(zip(df_regions.region, df_regions.Zone))
    d_idx_to_region_large = Dict(zip(df_regions.Zone, df_regions.Region_Large))
    d_region_to_region_large = Dict(zip(df_regions.region, df_regions.Region_Large))

    ### Read Capacities
    df_capacities = CSV.read(inputdir*"capacities.csv", DataFrame)
    capacities = df_capacities.MW
    
    ### Read Load
    df_load = CSV.read(inputdir*"load.csv", DataFrame)
    
    ### Read Resources
    df_res = CSV.read(inputdir*"resources.csv", DataFrame)
    replace!(df_res.Fuel, "natural gas" => "natural_gas")

    G = size(df_res, 1)
    
    ### Read Capacity Factors
    df_cf = CSV.read(inputdir*"resource_profiles.csv", DataFrame)
    
    ### Read Fuel Prices (2024USD/MMBtu) and Emissions Rates (kgCO2/MMBtu)
    df_fuel = CSV.read(inputdir*"fuel.csv", DataFrame)

    ### Because we are using constant fuel prices (for now), let's calculate single marginal cost of generation for all techs
    df_res = leftjoin(df_res, df_fuel, on = :Fuel)
    df_res = sort(df_res, :R_ID)
    df_res.co2_kg_mmbtu = replace(df_res.co2_kg_mmbtu, missing => 0)
    df_res.price_usd_mmbtu = replace(df_res.price_usd_mmbtu, missing => 0)
    df_res.Fuel_Cost_per_MWh = df_res.price_usd_mmbtu.*df_res.Heat_Rate_MMBTU_per_MWh
    df_res.Marginal_Cost_per_MWh = df_res.Var_OM_Cost_per_MWh + df_res.Fuel_Cost_per_MWh
    
    ### Read Grid Prices
    df_prices = CSV.read(inputdir*"grid_prices.csv", DataFrame)
    df_prices[!, Not(1)] .= round.(df_prices[!, Not(1)], digits = 2) # Round prices to the nearest cent for objective range reasons. 
    
    ### Read Grid Withdrawal Limits
    df_grid_limits = CSV.read(inputdir*"grid_withdrawal_limits.csv", DataFrame)
    
    ### Read Grid Emissions Rates 
    df_grid_emis = CSV.read(inputdir*"grid_emissions_rates.csv", DataFrame)
    
    return R, l_regions, d_idx_to_region, d_region_to_idx, d_idx_to_region_large, d_region_to_region_large, df_regions, df_capacities, capacities, df_res, G, df_cf, df_load, df_fuel, df_prices, df_grid_limits, df_grid_emis
end
    
function build_model(scenario_name, T, c_nse, eta, storage_duration, include_spatial_flex, include_temporal_flex, R, l_regions, d_idx_to_region, d_region_to_idx, d_idx_to_region_large, d_region_to_region_large, df_regions, df_capacities, capacities, df_res, G, df_cf, df_load, df_fuel, df_prices, df_grid_limits, df_grid_emis)
    ### Initialize MODEL with Time Limit
    println("Building Model: $scenario_name...")

    model = Model(Gurobi.Optimizer)
    set_optimizer_attribute(model, "TimeLimit", 3600)  # (one hour limit)

    # Crossover was taking too long -- use barrier only and accept the non-vertex solution.
    set_optimizer_attribute(model, "Method", 2)      # barrier only
    set_optimizer_attribute(model, "Crossover", 0)   # return the barrier solution

    ### Define Decision Variables

    ## First Stage: Investments
    println("First Stage Decision Variables...")
    @variable(model, x[1:G]>=0)          # x_g, MW final capacity of each resource g

    # Second Stage: Operations
    println("Second Stage Decision Variables...")
    @variable(model, gamma[1:R,1:T] >= 0)    # \gamma_it, MWh of grid withdrawal for data centers in region r in each hour t
    @variable(model, y[1:G,1:T] >= 0)    # y_gt, MWh to generate from each resource g in each hour t
    @variable(model, u[1:R,1:T] >= 0)    # u_it, MWh unmet demand (non-served energy) in each hour t in each region r
    @variable(model, w[1:G,1:T] >= 0)    # w_gt, MWh state of charge in battery g in each hour t 
    @variable(model, wc[1:G,1:T] >= 0)    # w_gt, MWh charged by battery g in each hour t


    ### FLEXIBILITY VARIABLES
    # New form of flexibility variables: fewer dimensions, more tractable, not necessary to know where the loads are going
    @variable(model, l[1:R,1:T] >= 0)    # l_rt, MWh of compute load in region r and hour t after flexibility is applied

    # Spatial Flexibility
    @variable(model, sp[1:R,1:T])   # net load shifted INTO region r in hour t (MWh; negative = out)
    #@variable(model, tp[1:R,1:T])   # net load shifted INTO hour t within region r (MWh)

    # Temporal Flexibility
    max_time_shift = 24 # hours, delay or advance
    # Delay: load is taken out of hour t and served later
    @variable(model, d[1:R,1:T] >= 0)   # ("d" for deferred) MWh nominal load deferred out of hour t
    @variable(model, c[1:R,1:T] >= 0)   # ("c" for caught up) MWh deferred load caught up in hour t
    @variable(model, b[1:R,1:T] >= 0)   # ("b" for backlog) MWh backlog (deferred, not yet served) at the end of hour t

    # Advance: load is served in hour t ahead of its nominal hour
    @variable(model, a[1:R,1:T] >= 0)   # ("a" for advance) MWh extra load served early in hour t
    @variable(model, p[1:R,1:T] >= 0)   # ("p" for pre-met) MWh nominal load in hour t that was already served earlier
    @variable(model, e[1:R,1:T] >= 0)   # ("e" for early) MWh prepaid balance (served early, not yet due) at the end of hour t

    if include_spatial_flex == 1
        println("Spatial Flexibility...")
        # load moved between regions adds up to zero in every hour
        @constraint(model, SpatialConservation[t=1:T], sum(sp[r,t] for r in 1:R) == 0)
    else
        fix.(sp, 0.0; force = true)
    end

    if include_temporal_flex == 1
        println("Temporal Flexibility...")
        # Delay
        @constraint(model, Backlog[r=1:R,t=1:T], b[r,t] == (t > 1 ? b[r,t-1] : 0) + d[r,t] - c[r,t])
        @constraint(model, BacklogEnd[r=1:R], b[r,T] == 0)
        # Max delay: the backlog can only hold load deferred in the last max_time_shift hours,
        # so load deferred in hour s is served by hour s+max_time_shift at the latest
        @constraint(model, MaxDelay[r=1:R,t=1:T], b[r,t] <= sum(d[r,s] for s in max(1,t-max_time_shift+1):t))

        # Advance
        @constraint(model, Prepaid[r=1:R,t=1:T], e[r,t] == (t > 1 ? e[r,t-1] : 0) + a[r,t] - p[r,t])
        @constraint(model, PrepaidEnd[r=1:R], e[r,T] == 0)
        # Max advance: the prepaid balance must be used up by reductions in the next max_time_shift hours,
        # so load served early in hour s belongs to an hour no later than s+max_time_shift
        @constraint(model, MaxAdvance[r=1:R,t=1:T-1], e[r,t] <= sum(p[r,s] for s in t+1:min(T,t+max_time_shift)))

        # Flexibility Lower Bound: Can't delay and advance more load in hour t than exists
        @constraint(model, MoveLimit[r=1:R,t=1:T], d[r,t] + p[r,t] <= df_load[t,d_idx_to_region[r]])
    else
        for v in (d, c, b, a, p, e)
            fix.(v, 0.0; force = true)
        end
    end


    ### Define Objective: Minimize Annualized Investment and Operational Costs
    println("Objective...")
    @objective(model, Min, sum((df_res.Adj_Inv_Cost_per_MWyr[g] + df_res.Adj_FOM_Cost_per_MWyr[g])*x[g] for g in 1:G)  +  (sum( df_res.Marginal_Cost_per_MWh[g]*y[g,t] for g in 1:G for t in 1:T ) + sum( df_prices[t,d_idx_to_region[r]]*gamma[r,t] + c_nse*u[r,t] for r in 1:R for t in 1:T))  )

    ### Define Constraints

    ## First Stage: Investments
    println("First Stage Constraints...")
    # 1) __Max Capacity__: Installed capacity cannot exceed its maximum.
    @constraint(model, MaxCapacity[g=1:G; df_res.Max_Cap_MW[g] > 0],  x[g] <= df_res.Max_Cap_MW[g])

    ## Second Stage: Operations
    println("Second Stage Constraints...")

    println(" ...Power Balance...")
    # 2) __Power Balance__: All power in (behind-the-meter generation + grid withdrawals + unmet demand ) = All power out (demand + storage charge). ($g \in r$ is short-hand for all data-center-owned behind-the-meter resources g in the region r)
    @constraint(model, PowerBalance[r=1:R,t=1:T],  sum(y[g,t] for g in findall(df_res.Zone.==r)) + gamma[r,t] + u[r,t] == l[r,t] + sum(wc[g,t] for g in findall((df_res.Zone.==r) .& (df_res.STOR.==1))) )

    # 3) __Grid Withdrawal__: Data centers in region r in hour t cannot withdraw more from the power grid than they did in the grid model.
    @constraint(model, GridWithdrawalLimit[r=1:R,t=1:T], gamma[r,t] <= df_grid_limits[t,d_idx_to_region[r]])

    # 4) __Max Generation__: Power generated cannot exceed installed capacity times its hourly capacity factor.
    @constraint(model, MaxGeneration[g=1:G,t=1:T],  y[g,t] <= df_cf[t,df_res.Resource[g]]*x[g] )

    println(" ...Ramp Rates...")
    # 5) __Ramp Rates__: Maximum change in generation between hour t and hour t+1. (Only need be applied for thermal resources)
    @constraint(model, RampRatesLB[g in findall((df_res.THERM.==1) .& (df_res.R_ID.<=G)),t=1:T-1],  y[g,t+1] >= y[g,t] - df_res.Ramp_Dn_Percentage[g]*x[g]  ) 
    @constraint(model, RampRatesUB[g in findall((df_res.THERM.==1) .& (df_res.R_ID.<=G)),t=1:T-1],  y[g,t+1] <= y[g,t] + df_res.Ramp_Up_Percentage[g]*x[g]  ) 

    println(" ...Storage...")
    # 6) __SOC Balance__: SOC in each battery g in hour t is equal to the SOC in the previous hour plus what was added through charging, less what was taken away by discharging. (Only need be applied for storage resources)
    @constraint(model, SOCbalance[g in findall((df_res.R_ID.<=G) .& (df_res.STOR.==1)),t=2:T], w[g,t] == w[g,t-1] + eta*wc[g,t-1] - y[g,t-1] )
    @constraint(model, SOCbalanceInit[g in findall((df_res.R_ID.<=G) .& (df_res.STOR.==1))], w[g,1] == 0 )
    @constraint(model, SOCbalanceEnd[g in findall((df_res.R_ID.<=G) .& (df_res.STOR.==1))], w[g,T] - y[g,T] >= 0 )
    @constraint(model, NonStorage_SOC[g in findall((df_res.R_ID.<=G) .& (df_res.STOR.==0)),t=1:T], w[g,t] == 0 )
    @constraint(model, NonStorage_Charge[g in findall((df_res.R_ID.<=G) .& (df_res.STOR.==0)),t=1:T], wc[g,t] == 0 )


    # 7) __Storage Capacity__: SOC cannot exceed the battery's power capacity muliplied by its duration. (Only need be applied for storage resources)
    @constraint(model, StorageCap[g in findall((df_res.R_ID.<=G) .& (df_res.STOR.==1)),t=1:T], w[g,t] <= 4*x[g] )

    # 8) __Charge Capacity__: Charge and discharge cannot exceed power capacity. (Only need be applied for storage resources)
    @constraint(model, ChargeCap[g in findall((df_res.R_ID.<=G) .& (df_res.STOR.==1)),t=1:T], wc[g,t] <= x[g] )

    println(" ...Flexibility...")
    # 9) __Net Data Center Load__: The total data center load is the nominal load, plus any shifted in (spatially or temporally), less any shifted out.
    #@constraint(model, NetDataCenterLoad[r=1:R,t=1:T], l[r,t] == df_load[t,d_idx_to_region[r]] + sum(fs[i,r,t] for i in 1:R) - sum(fs[r,i,t] for i in 1:R) + sum(ft[r,s,t] for s in 1:T) - sum(ft[r,t,s] for s in 1:T))
    #@constraint(model, NetDataCenterLoad[r=1:R,t=1:T], l[r,t] == df_load[t,d_idx_to_region[r]] + sp[r,t] + tp[r,t])
    @constraint(model, NetDataCenterLoad[r=1:R,t=1:T], l[r,t] == df_load[t,d_idx_to_region[r]] + sp[r,t] - d[r,t] + c[r,t] + a[r,t] - p[r,t])

    # 10) __Flexibility Bounds__: The total data center load, after flexibility, cannot go below zero (implied above in definition) and cannot exceed the region's total capacity.
    @constraint(model, FlexUB[r=1:R,t=1:T], l[r,t] <= capacities[r])  
    
    return model 
end

#=
Post-processing for the behind-the-meter (BTM) capacity expansion + dispatch model.

Usage (after optimize!(model)):

    include("postprocess_results.jl")
    df_grid_emis = CSV.read("grid_emissions_rates.csv", DataFrame)
    outputdir    = "results"
    results = postprocess_results(model)   # other inputs default to the globals of the same name

All tables are written as CSVs to `outputdir` and also returned as a NamedTuple of DataFrames.

Assumes T = 8760 hours, so operating costs and emissions are annual totals.
If you run on a subset of hours, scale the operating results before comparing them
with the annualized fixed costs.
=#

# Zero out small solver noise (e.g. -1e-12) so CSVs and shares are clean
_clean(A; tol = 1e-5) = map(v -> abs(v) < tol ? 0.0 : v, A)

# Hourly wide table: one row per hour, one column per name
# A::AbstractMatrix, names::Vector{String}
function _hourly_table(A, names)
    df = DataFrame(permutedims(A), names; makeunique = true)
    insertcols!(df, 1, :Hour => 1:size(A, 2))
    return df
end

_safe_share(e) = (s = sum(e); s == 0 ? zero.(e) : 100 .* e ./ s)

"""
    postprocess_results(model, df_res, df_prices, df_load, d_idx_to_region, c_nse;
                        outputdir="results", storage_as_net=false, stor_duration_hrs=4.0)

Reads the solution of the BTM data-center model and writes:

  * `capacity.csv`             – final capacity per resource, annual generation/charging, capacity factor,
                                 annual fixed and variable cost, and emissions
  * `generation_MWh.csv`       – hourly y[g,t] (storage: discharge), one column per resource
  * `grid_withdrawals_MWh.csv` – hourly gamma[r,t], one column per region
  * `nse_MWh.csv`              – hourly u[r,t], one column per region
  * `storage_soc_MWh.csv`      – hourly w[g,t], storage resources only
  * `storage_charge_MWh.csv`   – hourly wc[g,t], storage resources only
  * `generation_mix.csv`       – long format: Region (incl. "System"), Category, Source, Energy_GWh, Share_pct
  * `generation_mix_pct.csv`   – the shares in wide format (Source × Region)
  * `generation_mix_GWh.csv`   – the energy in wide format (Source × Region)
  * `costs_by_region.csv`      – annualized cost by type and region, plus a "Total" row
  * `region_summary.csv`       – demand, supply by category and its shares, storage flows,
                                 BTM (Scope 1) and grid (Scope 2) emissions
  * `emissions_hourly_tonnes.csv` – hourly BTM, grid and total emissions per region
                                 (only when `df_grid_emis` is given)

With load flexibility (the model has a variable `l`), it also writes:

  * `load_served_MWh.csv`      – hourly load actually served, l[r,t], one column per region
  * `load_nominal_MWh.csv`     – hourly nominal load from df_load, one column per region
  * `spatial_shift_MWh.csv`    – hourly net load shifted INTO each region, sp[r,t] (if `sp` exists)
  * `temporal_shift_MWh.csv`   – hourly net load shifted INTO each hour, c + a − d − p (if d, c, a, p exist)
  * `temporal_flex_detail_MWh.csv` – long format: Hour, Region, Deferred (d), Caught_Up (c),
                                 Backlog (b), Advanced (a), Pre_Met (p), Prepaid (e)

Flexibility conventions:
  * Every load-based figure (Demand_GWh, peak, power-balance check, cost per MWh of load,
    emissions per MWh of load) uses the load actually served, l. The nominal load is reported
    alongside it as Nominal_Demand_GWh / Nominal_Peak_MW.
  * The region summary reports *net* shifting (spatial in/out, temporal shift, total load moved).
    The gross components d, c, a, p are not unique: with the barrier-only solution (Crossover = 0)
    and no shifting cost, the model can defer and advance in the same hour at no cost, so
    gross totals can be inflated by offsetting moves. Interpret them with care.

Grid (Scope 2) emissions = Σ_t gamma[r,t] × grid rate[t,r]. `df_grid_emis` must have one
column per region with the same headers as `df_prices`, and T rows. Rates are assumed to be
in kg/MWh. If yours are in other units, set `grid_emis_scale` to convert them to kg/MWh
(e.g. 1000 for t/MWh, 0.453592 for lb/MWh). Grid withdrawals used to charge batteries are
included, because they are part of gamma.

Generation-mix convention: BTM resources are grouped by `technology`. By default, battery
*discharge* is counted as a supply source, so shares are of total supply
(= demand + battery charging). With `storage_as_net=true`, storage is reported as
discharge − charging (a small negative number, i.e. round-trip losses), so the shares
add up to the load.
"""
function postprocess_results(model, df_res=df_res, 
                                 df_prices=df_prices,
                                 df_load=df_load, 
                                 d_idx_to_region=d_idx_to_region,
                                 c_nse=c_nse,
                                 df_grid_emis=df_grid_emis,
                                 grid_emis_scale = 1.0,
                                 outputdir = outputdir,
                                 storage_as_net = false,
                                 stor_duration_hrs = 4.0)

    has_values(model) ||
        error("No primal solution available (termination status: $(termination_status(model))).")
    println("Termination status: ", termination_status(model))
    mkpath(outputdir)

    # ------------------------------------------------------------------
    # 1) Read decision variables
    # ------------------------------------------------------------------
    x_val     = _clean(value.(model[:x]))      # G
    y_val     = _clean(value.(model[:y]))      # G × T
    gamma_val = _clean(value.(model[:gamma]))  # R × T
    u_val     = _clean(value.(model[:u]))      # R × T
    w_val     = _clean(value.(model[:w]))      # G × T
    wc_val    = _clean(value.(model[:wc]))     # G × T

    G, T = size(y_val)
    R    = size(gamma_val, 1)
    T == 8760 || @warn "T = $T (not 8760): operating costs/emissions are NOT annual totals."

    res_names = string.(df_res.Resource[1:G])
    reg_cols  = [d_idx_to_region[r] for r in 1:R]   # column keys in df_prices / df_load
    reg_names = string.(reg_cols)
    zone      = Int.(df_res.Zone[1:G])
    tech      = string.(df_res.technology[1:G])
    is_stor   = df_res.STOR[1:G] .== 1
    stor_idx  = findall(is_stor)

    # Only storage charging is meaningful (wc of non-storage resources is not used in the balance)
    wc_val[.!is_stor, :] .= 0.0
    w_val[.!is_stor, :]  .= 0.0

    # Hourly prices and load per region (T × R)
    prices = hcat([Float64.(df_prices[1:T, c]) for c in reg_cols]...)
    load   = hcat([Float64.(df_load[1:T, c])   for c in reg_cols]...)

    # Hourly grid emissions rates (T × R), in kg/MWh
    if df_grid_emis === nothing
        @warn "No df_grid_emis given: grid (Scope 2) emissions are reported as 0."
        grid_rate = zeros(T, R)
    else
        nrow(df_grid_emis) >= T ||
            error("df_grid_emis has $(nrow(df_grid_emis)) rows but the model has T = $T hours.")
        missing_cols = [string(c) for c in reg_cols if !(string(c) in names(df_grid_emis))]
        isempty(missing_cols) ||
            error("df_grid_emis is missing region columns: $(join(missing_cols, ", "))")
        grid_rate = grid_emis_scale .*
                    hcat([Float64.(coalesce.(df_grid_emis[1:T, string(c)], 0.0)) for c in reg_cols]...)
    end

    # Load flexibility: from here on, `load` is the load actually served (l), and
    # `nominal_load` is the original df_load. Without flexibility the two are identical.
    vars         = object_dictionary(model)
    has_flex     = haskey(vars, :l)
    nominal_load = load                                          # T × R
    if has_flex
        l_val = _clean(value.(model[:l]))                        # R × T
        load  = permutedims(l_val)                               # T × R
    end
    has_spatial  = haskey(vars, :sp)
    has_temporal = all(k -> haskey(vars, k), (:d, :c, :b, :a, :p, :e))
    sp_val = has_spatial ? _clean(value.(model[:sp])) : zeros(R, T)
    if has_temporal
        d_val, c_val, b_val, a_val, p_val, e_val =
            (_clean(value.(model[k])) for k in (:d, :c, :b, :a, :p, :e))
    else
        d_val = c_val = b_val = a_val = p_val = e_val = zeros(R, T)
    end
    tnet_val = c_val .+ a_val .- d_val .- p_val                  # net load shifted INTO hour t (R × T)

    # ------------------------------------------------------------------
    # 2) Annual per-resource quantities, costs and emissions
    # ------------------------------------------------------------------
    gen_MWh    = vec(sum(y_val, dims = 2))
    charge_MWh = vec(sum(wc_val, dims = 2))

    inv_cost   = df_res.Adj_Inv_Cost_per_MWyr[1:G] .* x_val
    fom_cost   = df_res.Adj_FOM_Cost_per_MWyr[1:G] .* x_val
    fixed_cost = inv_cost .+ fom_cost
    var_cost   = df_res.Marginal_Cost_per_MWh[1:G] .* gen_MWh

    emis_rate  = Float64.(coalesce.(df_res.Emissions_Rate_kg_MWh[1:G], 0.0))
    emis_t     = emis_rate .* gen_MWh ./ 1e3   # kg -> tonnes

    cap_factor = [x_val[g] > 0 ? gen_MWh[g] / (x_val[g] * T) : 0.0 for g in 1:G]

    df_cap = DataFrame(
        R_ID                   = df_res.R_ID[1:G],
        Resource               = res_names,
        technology             = tech,
        Region                 = reg_names[zone],
        Zone                   = zone,
        Existing_Cap_MW        = df_res.Existing_Cap_MW[1:G],
        Max_Cap_MW             = df_res.Max_Cap_MW[1:G],
        Final_Cap_MW           = x_val,
        Cap_Change_MW          = x_val .- df_res.Existing_Cap_MW[1:G],
        Storage_Energy_Cap_MWh = ifelse.(is_stor, stor_duration_hrs .* x_val, 0.0),
        Annual_Gen_GWh         = gen_MWh ./ 1e3,
        Annual_Charge_GWh      = charge_MWh ./ 1e3,
        Capacity_Factor        = cap_factor,
        Investment_Cost        = inv_cost,
        FOM_Cost               = fom_cost,
        Variable_Cost          = var_cost,
        Emissions_tonnes       = emis_t,
    )

    # ------------------------------------------------------------------
    # 3) Hourly decision-variable tables
    # ------------------------------------------------------------------
    df_gen    = _hourly_table(y_val, res_names)
    df_grid   = _hourly_table(gamma_val, reg_names)
    df_nse    = _hourly_table(u_val, reg_names)
    df_soc    = _hourly_table(w_val[stor_idx, :], res_names[stor_idx])
    df_charge = _hourly_table(wc_val[stor_idx, :], res_names[stor_idx])

    # ------------------------------------------------------------------
    # 4) Generation mix (by region and system-wide)
    # ------------------------------------------------------------------
    mix = DataFrame(Region = String[], Category = String[], Source = String[], Energy_GWh = Float64[])
    for r in 1:R
        gs = findall(==(r), zone)
        for k in unique(tech[gs])
            members = filter(g -> tech[g] == k, gs)
            e = sum(gen_MWh[members])
            storage_as_net && (e -= sum(charge_MWh[members]))
            push!(mix, (reg_names[r], "Behind-the-meter", k, e / 1e3))
        end
        push!(mix, (reg_names[r], "Grid", "Grid procurement", sum(gamma_val[r, :]) / 1e3))
        push!(mix, (reg_names[r], "Non-served energy", "Non-served energy", sum(u_val[r, :]) / 1e3))
    end
    sys_mix = combine(groupby(mix, [:Category, :Source]), :Energy_GWh => sum => :Energy_GWh)
    insertcols!(sys_mix, 1, :Region => "System")
    mix = vcat(sys_mix, mix)
    transform!(groupby(mix, :Region), :Energy_GWh => _safe_share => :Share_pct)

    mix_pct = unstack(mix[:, [:Category, :Source, :Region, :Share_pct]], :Region, :Share_pct; fill = 0.0)
    mix_gwh = unstack(mix[:, [:Category, :Source, :Region, :Energy_GWh]], :Region, :Energy_GWh; fill = 0.0)

    # ------------------------------------------------------------------
    # 5) Costs by type and region
    # ------------------------------------------------------------------
    grid_cost_r = [sum(prices[:, r] .* gamma_val[r, :]) for r in 1:R]
    nse_cost_r  = [c_nse * sum(u_val[r, :]) for r in 1:R]
    fixed_r     = [sum(fixed_cost[zone .== r]; init = 0.0) for r in 1:R]
    inv_r       = [sum(inv_cost[zone .== r];   init = 0.0) for r in 1:R]
    fom_r       = [sum(fom_cost[zone .== r];   init = 0.0) for r in 1:R]
    var_r       = [sum(var_cost[zone .== r];   init = 0.0) for r in 1:R]
    demand_r    = vec(sum(load, dims = 1))     # MWh

    df_cost = DataFrame(
        Region             = reg_names,
        Investment_Cost    = inv_r,
        FOM_Cost           = fom_r,
        Inv_and_FOM_Cost   = fixed_r,
        BTM_Variable_Cost  = var_r,
        Grid_Procurement   = grid_cost_r,
        Non_Served_Energy  = nse_cost_r,
    )
    df_cost.Total_Cost = df_cost.Inv_and_FOM_Cost .+ df_cost.BTM_Variable_Cost .+
                         df_cost.Grid_Procurement .+ df_cost.Non_Served_Energy
    df_cost.Demand_MWh = copy(demand_r)   # copy: push! below would otherwise also extend demand_r
    push!(df_cost, (Region = "Total",
                    Investment_Cost   = sum(inv_r),
                    FOM_Cost          = sum(fom_r),
                    Inv_and_FOM_Cost  = sum(fixed_r),
                    BTM_Variable_Cost = sum(var_r),
                    Grid_Procurement  = sum(grid_cost_r),
                    Non_Served_Energy = sum(nse_cost_r),
                    Total_Cost        = sum(df_cost.Total_Cost),
                    Demand_MWh        = sum(demand_r)))
    df_cost.Avg_Cost_per_MWh_Load = [d > 0 ? c / d : NaN for (c, d) in zip(df_cost.Total_Cost, df_cost.Demand_MWh)]

    # Check: the cost breakdown should reproduce the objective value
    obj  = objective_value(model)
    gap  = abs(df_cost.Total_Cost[end] - obj) / max(abs(obj), 1.0)
    println("Total cost from breakdown: ", round(df_cost.Total_Cost[end], digits = 0),
            " | objective_value: ", round(obj, digits = 0),
            " | relative difference: ", gap)
    gap > 1e-5 && @warn "Cost breakdown differs from the objective value by $(gap*100)%."

    # ------------------------------------------------------------------
    # 6) Region summary (energy balance, shares, storage, emissions)
    # ------------------------------------------------------------------
    btm_gen_r = [sum(gen_MWh[zone .== r]; init = 0.0) for r in 1:R]
    chg_r     = [sum(charge_MWh[zone .== r]; init = 0.0) for r in 1:R]
    dis_r     = [sum(gen_MWh[(zone .== r) .& is_stor]; init = 0.0) for r in 1:R]
    grid_r    = vec(sum(gamma_val, dims = 2))
    nse_r     = vec(sum(u_val, dims = 2))
    emis_r    = [sum(emis_t[zone .== r]; init = 0.0) for r in 1:R]               # BTM, tonnes

    # Grid (Scope 2) emissions, tonnes: hourly (T × R) and annual (R)
    grid_emis_hourly = permutedims(gamma_val) .* grid_rate ./ 1e3
    grid_emis_r      = vec(sum(grid_emis_hourly, dims = 1))
    tot_emis_r       = emis_r .+ grid_emis_r
    btm_net_r = storage_as_net ? btm_gen_r .- chg_r : btm_gen_r
    supply_r  = btm_net_r .+ grid_r .+ nse_r

    # Flexibility metrics (all zero without flexibility), MWh
    nom_demand_r = vec(sum(nominal_load, dims = 1))
    sp_in_r      = vec(sum(max.(sp_val, 0.0), dims = 2))          # load received from other regions
    sp_out_r     = vec(sum(max.(-sp_val, 0.0), dims = 2))         # load sent to other regions
    t_shift_r    = vec(sum(max.(-tnet_val, 0.0), dims = 2))       # load moved out of its nominal hour (net)
    moved_r      = vec(sum(max.(nominal_load .- load, 0.0), dims = 1))  # nominal (hour, region) load not served there

    df_reg = DataFrame(
        Region                 = reg_names,
        Demand_GWh             = demand_r ./ 1e3,
        Peak_Demand_MW         = vec(maximum(load, dims = 1)),
        Nominal_Demand_GWh     = nom_demand_r ./ 1e3,
        Nominal_Peak_MW        = vec(maximum(nominal_load, dims = 1)),
        Spatial_In_GWh         = sp_in_r ./ 1e3,
        Spatial_Out_GWh        = sp_out_r ./ 1e3,
        Net_Spatial_Import_GWh = (sp_in_r .- sp_out_r) ./ 1e3,
        Temporal_Shift_GWh     = t_shift_r ./ 1e3,
        Load_Moved_GWh         = moved_r ./ 1e3,
        Load_Moved_pct         = [d > 0 ? 100m / d : 0.0 for (m, d) in zip(moved_r, nom_demand_r)],
        BTM_Gen_GWh            = btm_net_r ./ 1e3,
        Grid_GWh               = grid_r ./ 1e3,
        NSE_GWh                = nse_r ./ 1e3,
        Storage_Discharge_GWh  = dis_r ./ 1e3,
        Storage_Charge_GWh     = chg_r ./ 1e3,
        BTM_Share_pct          = [s > 0 ? 100b / s : 0.0 for (b, s) in zip(btm_net_r, supply_r)],
        Grid_Share_pct         = [s > 0 ? 100g / s : 0.0 for (g, s) in zip(grid_r, supply_r)],
        NSE_Share_pct          = [s > 0 ? 100n / s : 0.0 for (n, s) in zip(nse_r, supply_r)],
        BTM_Emissions_tonnes   = emis_r,
        Grid_Emissions_tonnes  = grid_emis_r,
        Total_Emissions_tonnes = tot_emis_r,
        Grid_Emis_Share_pct    = [e > 0 ? 100g / e : 0.0 for (g, e) in zip(grid_emis_r, tot_emis_r)],
        Avg_Grid_Rate_kg_per_MWh = [w > 0 ? 1e3g / w : 0.0 for (g, w) in zip(grid_emis_r, grid_r)],
        Total_Emis_kg_per_MWh_Load = [d > 0 ? 1e3e / d : 0.0 for (e, d) in zip(tot_emis_r, demand_r)],
    )
    tot_supply = sum(supply_r)
    push!(df_reg, (Region = "System",
                   Demand_GWh = sum(demand_r) / 1e3,
                   Peak_Demand_MW = maximum(vec(sum(load, dims = 2))),   # coincident peak
                   Nominal_Demand_GWh = sum(nom_demand_r) / 1e3,
                   Nominal_Peak_MW = maximum(vec(sum(nominal_load, dims = 2))),
                   Spatial_In_GWh = sum(sp_in_r) / 1e3,
                   Spatial_Out_GWh = sum(sp_out_r) / 1e3,
                   Net_Spatial_Import_GWh = (sum(sp_in_r) - sum(sp_out_r)) / 1e3,
                   Temporal_Shift_GWh = sum(t_shift_r) / 1e3,
                   Load_Moved_GWh = sum(moved_r) / 1e3,
                   Load_Moved_pct = sum(nom_demand_r) > 0 ? 100 * sum(moved_r) / sum(nom_demand_r) : 0.0,
                   BTM_Gen_GWh = sum(btm_net_r) / 1e3,
                   Grid_GWh = sum(grid_r) / 1e3,
                   NSE_GWh = sum(nse_r) / 1e3,
                   Storage_Discharge_GWh = sum(dis_r) / 1e3,
                   Storage_Charge_GWh = sum(chg_r) / 1e3,
                   BTM_Share_pct = 100 * sum(btm_net_r) / tot_supply,
                   Grid_Share_pct = 100 * sum(grid_r) / tot_supply,
                   NSE_Share_pct = 100 * sum(nse_r) / tot_supply,
                   BTM_Emissions_tonnes = sum(emis_r),
                   Grid_Emissions_tonnes = sum(grid_emis_r),
                   Total_Emissions_tonnes = sum(tot_emis_r),
                   Grid_Emis_Share_pct = sum(tot_emis_r) > 0 ? 100 * sum(grid_emis_r) / sum(tot_emis_r) : 0.0,
                   Avg_Grid_Rate_kg_per_MWh = sum(grid_r) > 0 ? 1e3 * sum(grid_emis_r) / sum(grid_r) : 0.0,
                   Total_Emis_kg_per_MWh_Load = 1e3 * sum(tot_emis_r) / sum(demand_r)))

    # Hourly emissions by region (long format): BTM, grid and total, tonnes
    btm_emis_hourly = hcat([vec(sum(emis_rate[zone .== r] .* y_val[zone .== r, :], dims = 1)) ./ 1e3
                            for r in 1:R]...)                                    # T × R
    df_emis_hourly = DataFrame(
        Hour         = repeat(1:T, outer = R),
        Region       = repeat(reg_names, inner = T),
        BTM_tonnes   = vec(btm_emis_hourly),
        Grid_tonnes  = vec(grid_emis_hourly),
    )
    df_emis_hourly.Total_tonnes = df_emis_hourly.BTM_tonnes .+ df_emis_hourly.Grid_tonnes

    # Energy balance check: gen + grid + NSE − charging − load should be ~0 every hour
    imbalance = maximum(abs.(
        hcat([vec(sum(y_val[zone .== r, :], dims = 1)) .+ gamma_val[r, :] .+ u_val[r, :] .-
              vec(sum(wc_val[zone .== r, :], dims = 1)) .- load[:, r] for r in 1:R]...)))
    println("Max hourly power-balance residual: ", imbalance, " MWh")
    if has_flex
        # l should equal nominal load + net spatial shift + net temporal shift
        flex_resid = maximum(abs.(l_val .- (permutedims(nominal_load) .+ sp_val .+ tnet_val)))
        println("Max load-definition residual:      ", flex_resid, " MWh")
        println("Annual load moved by flexibility:  ", round(sum(moved_r) / 1e3, digits = 1), " GWh (",
                round(100 * sum(moved_r) / max(sum(nom_demand_r), 1.0), digits = 2), "% of nominal load)")
    end

    # ------------------------------------------------------------------
    # 7) Write everything
    # ------------------------------------------------------------------
    files = (
        capacity             = df_cap,
        generation_MWh       = df_gen,
        grid_withdrawals_MWh = df_grid,
        nse_MWh              = df_nse,
        storage_soc_MWh      = df_soc,
        storage_charge_MWh   = df_charge,
        generation_mix       = mix,
        generation_mix_pct   = mix_pct,
        generation_mix_GWh   = mix_gwh,
        costs_by_region      = df_cost,
        region_summary       = df_reg,
    )
    if df_grid_emis !== nothing
        files = merge(files, (emissions_hourly_tonnes = df_emis_hourly,))
    end
    if has_flex
        files = merge(files, (load_served_MWh  = _hourly_table(l_val, reg_names),
                              load_nominal_MWh = _hourly_table(permutedims(nominal_load), reg_names)))
    end
    if has_spatial
        files = merge(files, (spatial_shift_MWh = _hourly_table(sp_val, reg_names),))
    end
    if has_temporal
        long = X -> vec(permutedims(X))   # R × T -> long vector, hours fastest within each region
        df_tflex = DataFrame(Hour = repeat(1:T, outer = R), Region = repeat(reg_names, inner = T),
                             Deferred = long(d_val), Caught_Up = long(c_val), Backlog = long(b_val),
                             Advanced = long(a_val), Pre_Met = long(p_val), Prepaid = long(e_val))
        files = merge(files, (temporal_shift_MWh = _hourly_table(tnet_val, reg_names),
                              temporal_flex_detail_MWh = df_tflex))
    end
    for (name, df) in pairs(files)
        CSV.write(joinpath(outputdir, "$(name).csv"), df)
    end

    println("\n=== System summary ===")
    println("Total annual cost:        \$", round(df_cost.Total_Cost[end] / 1e6, digits = 2), " M")
    println("  Investment + FOM:       \$", round(df_cost.Inv_and_FOM_Cost[end] / 1e6, digits = 2), " M")
    println("  BTM variable:           \$", round(df_cost.BTM_Variable_Cost[end] / 1e6, digits = 2), " M")
    println("  Grid procurement:       \$", round(df_cost.Grid_Procurement[end] / 1e6, digits = 2), " M")
    println("  Non-served energy:      \$", round(df_cost.Non_Served_Energy[end] / 1e6, digits = 2), " M")
    println("BTM / Grid / NSE shares:  ", round(df_reg.BTM_Share_pct[end], digits = 1), "% / ",
            round(df_reg.Grid_Share_pct[end], digits = 1), "% / ",
            round(df_reg.NSE_Share_pct[end], digits = 1), "%")
    println("BTM (Scope 1) emissions:  ", round(df_reg.BTM_Emissions_tonnes[end], digits = 0), " tonnes")
    println("Grid (Scope 2) emissions: ", round(df_reg.Grid_Emissions_tonnes[end], digits = 0), " tonnes")
    println("Total emissions:          ", round(df_reg.Total_Emissions_tonnes[end], digits = 0), " tonnes (",
            round(df_reg.Total_Emis_kg_per_MWh_Load[end], digits = 1), " kg/MWh of load)")
    if has_flex
        println("Load moved by flexibility: ", round(df_reg.Load_Moved_GWh[end], digits = 1), " GWh (",
                round(df_reg.Load_Moved_pct[end], digits = 2), "% of nominal); spatial ",
                round(df_reg.Spatial_Out_GWh[end], digits = 1), " GWh, temporal ",
                round(df_reg.Temporal_Shift_GWh[end], digits = 1), " GWh")
    end
    println("Results written to: ", abspath(outputdir))

    return files
end


#=
LaTeX tables from post-processed scenario results.

Usage:
    include("make_tables.jl")

    # one scenario
    cap_gen_table("outputs/base/", "base"; scenario_label = "Base Case")

    # all scenarios: writes outputs/<scenario_name>/table_cap_gen.tex for each
    write_cap_gen_tables(scenarios; labels = Dict("base" => "Base Case", "spatial" => "Spatial Flexibility"))

The tables need \usepackage{booktabs} (rules) and \usepackage{float} ([H] placement).
=#

using CSV, DataFrames, Printf

# Technology rows, in table order (technology names as in df_res.technology), and display names.
# Technologies not listed here are added after these rows, alphabetically.
const TABLE_TECH_ORDER  = ["NGCC", "NGCT", "Solar", "Wind", "Battery"]
const TABLE_TECH_LABELS = Dict("Battery" => "Storage")

# One decimal place, without printing "-0.0"
_fmt1(x) = @sprintf("%.1f", abs(x) < 0.05 ? 0.0 : x)

_tex_escape(s) = replace(string(s), "\\" => "\\textbackslash{}", "_" => "\\_", "%" => "\\%",
                         "&" => "\\&", "#" => "\\#", "\$" => "\\\$")

"""
    cap_gen_table(outputdir, scenario_name; scenario_label=scenario_name,
                  filepath=joinpath(outputdir, "table_cap_gen.tex"))

Builds a LaTeX table of system-wide BTM capacity (GW, % of BTM capacity) and annual
energy (TWh, % of total supply) by technology, with summary rows for all BTM resources,
grid withdrawals and non-served energy. Writes it to `filepath` and returns the LaTeX string.

  * Capacity: Final_Cap_MW summed by technology (capacity.csv). Capacity % is the share of
    total BTM capacity.
  * Generation: Annual_Gen_GWh by technology (capacity.csv; storage = discharge), with grid
    and NSE from the "System" row of region_summary.csv. Generation % is the share of total
    supply (BTM + grid + NSE), so the BTM, grid and NSE rows add up to 100%.
  * Caption: "System Capacity and Generation Mix, <scenario_label>";
    label: tab:results_cap_gen_<scenario_name>.
"""
function cap_gen_table(outputdir::AbstractString, scenario_name::AbstractString;
                       scenario_label::AbstractString = scenario_name,
                       filepath::AbstractString = joinpath(outputdir, "table_cap_gen.tex"))

    cap = CSV.read(joinpath(outputdir, "capacity.csv"), DataFrame)
    reg = CSV.read(joinpath(outputdir, "region_summary.csv"), DataFrame)
    cap.technology = string.(cap.technology)
    sys = reg[string.(reg.Region) .== "System", :]
    nrow(sys) == 1 || error("No \"System\" row found in $(joinpath(outputdir, "region_summary.csv"))")

    # --- totals by technology ---
    by_tech = combine(groupby(cap, :technology),
                      :Final_Cap_MW => sum => :cap_MW, :Annual_Gen_GWh => sum => :gen_GWh)
    techs  = vcat(TABLE_TECH_ORDER, sort(setdiff(by_tech.technology, TABLE_TECH_ORDER)))
    lookup(col, t) = (i = findfirst(==(t), by_tech.technology); i === nothing ? 0.0 : by_tech[i, col])
    cap_GW  = [lookup(:cap_MW, t)  / 1e3 for t in techs]
    gen_TWh = [lookup(:gen_GWh, t) / 1e3 for t in techs]

    grid_TWh = sys.Grid_GWh[1] / 1e3
    nse_TWh  = sys.NSE_GWh[1]  / 1e3
    btm_cap  = sum(cap_GW)
    btm_gen  = sum(gen_TWh)
    tot_gen  = btm_gen + grid_TWh + nse_TWh
    pct(x, tot) = tot > 0 ? 100 * x / tot : 0.0

    # --- table body: one vector of cells per row ---
    body = [[_tex_escape(get(TABLE_TECH_LABELS, t, t)),
             _fmt1(cap_GW[i]), _fmt1(pct(cap_GW[i], btm_cap)),
             _fmt1(gen_TWh[i]), _fmt1(pct(gen_TWh[i], tot_gen))] for (i, t) in enumerate(techs)]
    summary = [
        ["\\textit{All BTM}", _fmt1(btm_cap), btm_cap > 0 ? "100" : "0.0",
         _fmt1(btm_gen), _fmt1(pct(btm_gen, tot_gen))],
        ["\\textit{Grid}", "na", "na", _fmt1(grid_TWh), _fmt1(pct(grid_TWh, tot_gen))],
        ["\\textit{NSE}",  "na", "na", _fmt1(nse_TWh),  _fmt1(pct(nse_TWh, tot_gen))],
    ]

    # Pad columns so the .tex source lines up
    allrows = vcat(body, summary)
    widths  = [maximum(length(r[j]) for r in allrows) for j in 1:5]
    fmtrow(r) = join([rpad(r[j], widths[j]) for j in 1:5], " & ") * " \\\\"

    tabname = "tab:results_cap_gen_" * replace(scenario_name, r"[^A-Za-z0-9_:-]" => "_")
    pad = " "^widths[1]

    io = IOBuffer()
    println(io, raw"\begin{table}[H]")
    println(io, raw"\centering")
    println(io, raw"\begin{tabular}{lrrrr} \toprule")
    # (in a raw string, \\ right before the closing quote would print as a single \)
    println(io, pad, raw" & \multicolumn{2}{c}{Capacity} & \multicolumn{2}{c}{Generation}", " \\\\")
    println(io, pad, raw" & \multicolumn{1}{c}{GW} & \multicolumn{1}{c}{\%} & \multicolumn{1}{c}{TWh} & \multicolumn{1}{c}{\%} \\ \midrule")
    for (i, r) in enumerate(body)
        println(io, fmtrow(r), i == length(body) ? raw" \midrule" : "")
    end
    for r in summary
        println(io, fmtrow(r))
    end
    println(io, raw"\bottomrule")
    println(io, raw"\end{tabular}")
    println(io, "\\caption{System Capacity and Generation Mix, ", _tex_escape(scenario_label), "}")
    println(io, "\\label{", tabname, "}")
    println(io, raw"\end{table}")
    tex = String(take!(io))

    mkpath(dirname(filepath))
    write(filepath, tex)
    println("Saved: ", abspath(filepath))
    return tex
end

"""
    write_cap_gen_tables(scenarios; labels=Dict(), outroot="outputs")

Runs `cap_gen_table` for every scenario in `scenarios`, reading from and writing to
`<outroot>/<scenario_name>/` (file `table_cap_gen.tex`). `labels` maps scenario names to
caption text (e.g. "base" => "Base Case"); scenarios without an entry use their name.
Returns a Dict of scenario name => LaTeX string.
"""
function write_cap_gen_tables(scenarios; labels::AbstractDict = Dict{String,String}(),
                              outroot::AbstractString = "outputs")
    return Dict(sc => cap_gen_table(joinpath(outroot, sc), sc; scenario_label = get(labels, sc, sc))
                for sc in scenarios)
end


#=
Basic visualizations of the BTM data-center model results.

Reads the CSVs written by postprocess_results() and saves stacked bar charts:

  1. capacity_by_region.png          – final BTM capacity (MW) by technology
  2. generation_mix_by_region.png    – annual supply (GWh): BTM technologies, grid, NSE
  3. generation_share_by_region.png  – the same mix as % of each region's supply
  4. costs_by_region.png             – annualized cost ($M) by type
  5. emissions_by_region.png         – BTM (Scope 1) vs grid (Scope 2) emissions (kt)

plot_dispatch() plots a sample week of hourly dispatch for one region, and
plot_dispatch_stack() stacks several regions (default PJM_Dom, ERC_REST, WECC_AZ) vertically.
plot_superregion_mix() shows one scenario's annual mix for the Mid-Atlantic, Texas and West
super-regions, and plot_superregion_mix_grid() arranges nine scenarios in a 3×3 grid.
plot_superregion_costs() and plot_superregion_cost_grid() do the same for annualized costs,
and plot_superregion_emissions() and plot_superregion_emissions_grid() for annual emissions.

Usage:
    include("plot_results.jl")
    plot_results("results")                 # reads from and saves into "results/"
    plot_results("results"; figdir="figs")  # saves into a separate folder
    for scenario_name in scenarios
        outputdir = "outputs/$scenario_name/"
        figuredir = "figures/$scenario_name/"
        plot_dispatch(outputdir, "PJM_Dom"; week = 30, figuredir = figuredir)
        plot_dispatch_stack(outputdir; week = 30, figuredir = figuredir)
    end
    plot_superregion_mix_grid(scenarios)    # -> figures/generation_mix_superregion_grid.png
    plot_superregion_cost_grid(scenarios)   # -> figures/costs_superregion_grid.png
    plot_superregion_emissions_grid(scenarios)   # -> figures/emissions_superregion_grid.png

Regions are in alphabetical order in every chart, and each technology keeps the same
color in every chart.
=#

using CSV, DataFrames, StatsPlots, Plots.Measures

# Validated categorical palette, in fixed order (never cycled)
const SERIES_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600",
                       "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
const OTHER_COLOR = "#a6a6a6"   # folded "Other" technologies
const GRID_COLOR  = "#6a4ce2"   # violet (slot 7)
const NSE_COLOR   = "#ec4647"   # red (slot 8)
const MAX_TECHS   = 6           # slots 1–6 for BTM technologies; the rest fold into "Other BTM"

# Shared styling for every chart
function _stacked_bar(M::AbstractMatrix, regions, labels, colors; title, ylabel, kwargs...)
    groupedbar(M;
        bar_position = :stack,
        label        = permutedims(labels),
        color        = permutedims(colors),
        linecolor    = :white, linewidth = 0.5,      # thin surface gap between segments
        xticks       = (1:length(regions), regions),
        xrotation    = 60,
        title        = title, ylabel = ylabel,
        legend       = :outertopright,
        grid         = :y, gridalpha = 0.25, framestyle = :axes,
        size         = (1400, 650),
        bottom_margin = 12mm, left_margin = 8mm,
        titlefontsize = 13, guidefontsize = 11, tickfontsize = 8, legendfontsize = 9,
        kwargs...)
end

# Pivot long data to a Region × Series matrix in the given orders (missing → 0)
function _matrix(df, rowcol, colcol, valcol, rows, cols)
    M = zeros(length(rows), length(cols))
    ri = Dict(r => i for (i, r) in enumerate(rows))
    ci = Dict(c => j for (j, c) in enumerate(cols))
    for row in eachrow(df)
        haskey(ri, row[rowcol]) && haskey(ci, row[colcol]) &&
            (M[ri[row[rowcol]], ci[row[colcol]]] += row[valcol])
    end
    return M
end

# Technology → color, ranked by system-wide generation (ties broken by capacity).
# The top MAX_TECHS keep their own color; the rest fold into "Other BTM".
# Shared by plot_results and plot_dispatch so colors match across all figures.
function _tech_palette(cap::DataFrame)
    tech_rank = combine(groupby(cap, :technology),
                        :Annual_Gen_GWh => sum => :gen, :Final_Cap_MW => sum => :cap)
    sort!(tech_rank, [:gen, :cap], rev = true)
    techs     = tech_rank.technology
    kept      = techs[1:min(MAX_TECHS, length(techs))]
    fold(t)   = t in kept ? t : "Other BTM"
    has_other = length(techs) > MAX_TECHS
    labels    = has_other ? vcat(kept, "Other BTM") : kept
    colors    = vcat(SERIES_COLORS[1:length(kept)], has_other ? [OTHER_COLOR] : String[])
    return fold, labels, colors
end

function plot_results(resultsdir::AbstractString = "results"; figdir::AbstractString = resultsdir)
    mkpath(figdir)

    cap  = CSV.read(joinpath(resultsdir, "capacity.csv"), DataFrame)
    mix  = CSV.read(joinpath(resultsdir, "generation_mix.csv"), DataFrame)
    cost = CSV.read(joinpath(resultsdir, "costs_by_region.csv"), DataFrame)
    reg  = CSV.read(joinpath(resultsdir, "region_summary.csv"), DataFrame)
    for df in (cap, mix, cost, reg)
        :Region in propertynames(df) && (df.Region = string.(df.Region))
    end
    cap.technology = string.(cap.technology)
    mix.Source     = string.(mix.Source)

    # Region order: alphabetical
    reg_only = filter(:Region => !=("System"), reg)
    regions  = sort(reg_only.Region)

    fold, tech_labels, tech_colors = _tech_palette(cap)

    # ------------------------------------------------------------------
    # 1) Capacity by region and technology (MW)
    # ------------------------------------------------------------------
    cap.TechGroup = fold.(cap.technology)
    M_cap = _matrix(cap, :Region, :TechGroup, :Final_Cap_MW, regions, tech_labels)
    keep  = vec(sum(M_cap, dims = 1)) .> 0            # drop technologies with no capacity anywhere
    p1 = _stacked_bar(M_cap[:, keep], regions, tech_labels[keep], tech_colors[keep];
                      title = "Behind-the-meter capacity by region", ylabel = "Capacity (MW)")
    savefig(p1, joinpath(figdir, "capacity_by_region.png"))

    # ------------------------------------------------------------------
    # 2–3) Generation mix by region: GWh and %
    # ------------------------------------------------------------------
    mix_r = filter(:Region => !=("System"), mix)
    mix_r.Group = [c == "Behind-the-meter" ? fold(s) : s for (c, s) in zip(mix_r.Category, mix_r.Source)]
    mix_labels = vcat(tech_labels, "Grid procurement", "Non-served energy")
    mix_colors = vcat(tech_colors, GRID_COLOR, NSE_COLOR)

    M_gen = _matrix(mix_r, :Region, :Group, :Energy_GWh, regions, mix_labels)
    keep  = vec(sum(abs.(M_gen), dims = 1)) .> 0
    p2 = _stacked_bar(M_gen[:, keep], regions, mix_labels[keep], mix_colors[keep];
                      title = "Annual energy supply by region", ylabel = "Energy (GWh)")
    savefig(p2, joinpath(figdir, "generation_mix_by_region.png"))

    M_pct = _matrix(mix_r, :Region, :Group, :Share_pct, regions, mix_labels)
    p3 = _stacked_bar(M_pct[:, keep], regions, mix_labels[keep], mix_colors[keep];
                      title = "Supply mix by region (% of each region's supply)",
                      ylabel = "Share of supply (%)", ylims = (0, 100))
    savefig(p3, joinpath(figdir, "generation_share_by_region.png"))

    # ------------------------------------------------------------------
    # 4) Costs by region and type ($M per year)
    # ------------------------------------------------------------------
    cost_r = filter(:Region => !=("Total"), cost)
    cost_r = cost_r[Int.(indexin(regions, cost_r.Region)), :]
    cost_cols   = [:Inv_and_FOM_Cost, :BTM_Variable_Cost, :Grid_Procurement, :Non_Served_Energy]
    cost_labels = ["Investment + fixed O&M", "BTM variable", "Grid procurement", "Non-served energy"]
    cost_colors = [SERIES_COLORS[1], SERIES_COLORS[2], GRID_COLOR, NSE_COLOR]
    M_cost = Matrix(cost_r[:, cost_cols]) ./ 1e6
    keep   = vec(sum(abs.(M_cost), dims = 1)) .> 0
    p4 = _stacked_bar(M_cost[:, keep], regions, cost_labels[keep], cost_colors[keep];
                      title = "Annualized cost by region", ylabel = "Cost (\$M per year)")
    savefig(p4, joinpath(figdir, "costs_by_region.png"))

    # ------------------------------------------------------------------
    # 5) Emissions by region: BTM (Scope 1) vs grid (Scope 2), kt
    # ------------------------------------------------------------------
    if :Grid_Emissions_tonnes in propertynames(reg_only)
        reg_o  = reg_only[Int.(indexin(regions, reg_only.Region)), :]
        M_emis = hcat(reg_o.BTM_Emissions_tonnes, reg_o.Grid_Emissions_tonnes) ./ 1e3
        p5 = _stacked_bar(M_emis, regions, ["Behind-the-meter (Scope 1)", "Grid (Scope 2)"],
                          [SERIES_COLORS[2], GRID_COLOR];
                          title = "Annual emissions by region", ylabel = "Emissions (kt)")
        savefig(p5, joinpath(figdir, "emissions_by_region.png"))
    end

    println("Figures saved to: ", abspath(figdir))
    return nothing
end


# ======================================================================
# Hourly dispatch plots
# ======================================================================

# Dedicated colors by technology name (as in df_res.technology), plus grid and NSE.
# Add an entry here if you introduce another technology.
const DISPATCH_COLORS = Dict(
    "NGCC"    => "#4682B4",   # steel blue
    "NGCT"    => "#8C8C8C",   # medium grey
    "Solar"   => "#F2C40F",   # yellow
    "Wind"    => "#8FCBEA",   # light blue
    "Battery" => "#7E3FA6",   # purple
    "Grid"    => "#2E9B4F",   # green
    "NSE"     => "#FF69B4",   # hot pink
)
const DISPATCH_ORDER     = ["NGCC", "NGCT", "Wind", "Solar", "Battery"]   # bottom → top; Grid, NSE on top
const UNKNOWN_TECH_COLOR = "#C8C8C8"

# Read the results files a dispatch plot needs (once per scenario)
function _read_dispatch_files(outputdir)
    rd(f)  = CSV.read(joinpath(outputdir, f), DataFrame)
    opt(f) = isfile(joinpath(outputdir, f)) ? rd(f) : nothing
    cap = rd("capacity.csv")
    cap.Region     = string.(cap.Region)
    cap.Resource   = string.(cap.Resource)
    cap.technology = string.(cap.technology)
    return (cap = cap, gen = rd("generation_MWh.csv"), grid = rd("grid_withdrawals_MWh.csv"),
            nse = rd("nse_MWh.csv"), chg = rd("storage_charge_MWh.csv"),
            served = opt("load_served_MWh.csv"), nominal = opt("load_nominal_MWh.csv"))
end

# Hourly series for one region: supply by category, battery charging, served and nominal load
function _region_dispatch(f, region)
    region in names(f.grid) ||
        error("Region \"$region\" not found. Available: $(join(names(f.grid)[2:end], ", "))")
    T = nrow(f.gen)
    hsum(df, cols) = isempty(cols) ? zeros(T) : vec(sum(Matrix{Float64}(df[:, cols]), dims = 2))

    cap_r  = filter(:Region => ==(region), f.cap)
    supply = Dict{String,Vector{Float64}}()
    for tech in unique(cap_r.technology)
        supply[tech] = hsum(f.gen, intersect(cap_r.Resource[cap_r.technology .== tech], names(f.gen)))
    end
    supply["Grid"] = Float64.(f.grid[:, region])
    supply["NSE"]  = Float64.(f.nse[:, region])
    charge = hsum(f.chg, intersect(cap_r.Resource, names(f.chg)))

    # Served load: from the flexibility output if present, otherwise from the power balance
    served  = f.served  === nothing ? sum(values(supply)) .- charge : Float64.(f.served[:, region])
    nominal = f.nominal === nothing ? served : Float64.(f.nominal[:, region])
    return (supply = supply, charge = charge, served = served, nominal = nominal)
end

# Stacking order for a set of categories: DISPATCH_ORDER first, then any other
# technologies alphabetically (warned about, drawn in light grey), then Grid and NSE
function _order_categories(present)
    known = [c for c in DISPATCH_ORDER if c in present]
    other = sort([c for c in present if !(c in DISPATCH_ORDER) && !(c in ("Grid", "NSE"))])
    isempty(other) ||
        @warn "No dedicated color for: $(join(other, ", ")) (drawn in light grey). Add to DISPATCH_COLORS and DISPATCH_ORDER."
    return vcat(known, other, [c for c in ("Grid", "NSE") if c in present])
end

# Categories that are non-zero somewhere in the year, in stacking order
function _dispatch_categories(ds)
    present = Set{String}()
    for d in ds, (cat, v) in d.supply
        any(>(0), v) && push!(present, cat)
    end
    return _order_categories(present)
end

# Hours to show: start_hour, else week number, else ndays centered on the peak of `peak_series`
function _dispatch_window(T, ndays, week, start_hour, peak_series)
    H = min(24 * ndays, T)
    s = start_hour !== nothing ? start_hour :
        week       !== nothing ? (week - 1) * 168 + 1 :
                                 argmax(peak_series) - H ÷ 2
    s = clamp(s, 1, T - H + 1)
    return s:(s + H - 1)
end

# Draw one dispatch panel into plot `p` (values converted from MWh per hour to GW)
function _dispatch_panel!(p, d, hrs, cats; labels = true, show_charge = true)
    n = length(hrs)
    k = 1e-3   # MW -> GW
    lower = zeros(n)
    for cat in cats
        v = haskey(d.supply, cat) ? k .* d.supply[cat][hrs] : zeros(n)
        upper = lower .+ v
        plot!(p, hrs, upper; fillrange = copy(lower), linewidth = 0, fillalpha = 0.9,
              seriescolor = get(DISPATCH_COLORS, cat, UNKNOWN_TECH_COLOR), label = labels ? cat : "")
        lower = upper
    end
    if show_charge
        plot!(p, hrs, -k .* d.charge[hrs]; fillrange = 0, linewidth = 0, fillalpha = 0.45,
              seriescolor = DISPATCH_COLORS["Battery"], label = labels ? "Battery Charging" : "")
    end
    hline!(p, [0]; color = "#9c9c9c", linewidth = 1, label = "")
    plot!(p, hrs, k .* d.nominal[hrs]; color = :black, linewidth = 1.5, linestyle = :dash,
          label = labels ? "Nominal Load" : "")
    plot!(p, hrs, k .* d.served[hrs]; color = :black, linewidth = 2,
          label = labels ? "Net Load" : "")
    return p
end

_day_ticks(hrs) = (first(hrs):24:last(hrs), ["Day $(div(h - 1, 24) + 1)" for h in first(hrs):24:last(hrs)])
_scenario_name(outputdir) = basename(normpath(outputdir))

"""
    plot_dispatch(outputdir, region; week=nothing, start_hour=nothing, ndays=7,
                  figuredir=outputdir, save=true)

Hourly dispatch for one region: stacked supply by technology (battery = discharge), grid
withdrawals and NSE, battery charging below zero, nominal load (dashed) and net load after
flexibility (solid). Y-axis in GW.

Window: `start_hour` if given, else calendar `week` (1–52), else the `ndays` days centered
on the region's peak net-load hour. Saved as `dispatch_<region>_h<start>.png` in `figuredir`.
"""
function plot_dispatch(outputdir::AbstractString, region::AbstractString;
                       week = nothing, start_hour = nothing, ndays::Integer = 7,
                       figuredir::AbstractString = outputdir, save::Bool = true)
    f    = _read_dispatch_files(outputdir)
    d    = _region_dispatch(f, region)
    hrs  = _dispatch_window(length(d.served), ndays, week, start_hour, d.served)
    cats = _dispatch_categories([d])

    p = plot(; size = (1500, 600),
             left_margin = 10mm, right_margin = 10mm, top_margin = 8mm, bottom_margin = 10mm,
             title = "$(_scenario_name(outputdir)): $region, hours $(first(hrs))–$(last(hrs))",
             titlefontsize = 13, ylabel = "GW", xlabel = "Hour", xticks = _day_ticks(hrs), xlims = (first(hrs), last(hrs)),
             grid = :y, gridalpha = 0.25, framestyle = :axes, legend = :outertopright,
             legendfontsize = 9, tickfontsize = 8, guidefontsize = 11)
    _dispatch_panel!(p, d, hrs, cats; show_charge = any(>(0), d.charge))

    if save
        mkpath(figuredir)
        fname = joinpath(figuredir, "dispatch_$(replace(region, r"[^A-Za-z0-9_-]" => "_"))_h$(first(hrs)).png")
        savefig(p, fname)
        println("Saved: ", abspath(fname))
    end
    return p
end

"""
    plot_dispatch_stack(outputdir; regions=["PJM_Dom", "ERC_REST", "WECC_AZ"],
                        week=nothing, start_hour=nothing, ndays=7, figuredir=outputdir, save=true)

Vertically stacked dispatch panels, one per region (top to bottom in the order given), over
the same hours, titled "Regional Data Center Operations, Week N", with y-axes in GW. One
shared two-row legend sits in its own strip below the bottom panel and covers every series
in any panel.
If the window comes from `start_hour` or the peak rather than `week`, N is the calendar
week containing the first hour shown. Default window: the `ndays` days centered on the peak of the regions'
combined net load. Saved as `dispatch_stack_h<start>.png` in `figuredir`.
"""
function plot_dispatch_stack(outputdir::AbstractString;
                             regions::AbstractVector = ["PJM_Dom", "ERC_REST", "WECC_AZ"],
                             week = nothing, start_hour = nothing, ndays::Integer = 7,
                             figuredir::AbstractString = outputdir, save::Bool = true)
    f    = _read_dispatch_files(outputdir)
    ds   = [_region_dispatch(f, r) for r in regions]
    hrs  = _dispatch_window(length(ds[1].served), ndays, week, start_hour, sum(d.served for d in ds))
    cats = _dispatch_categories(ds)
    show_charge = any(any(>(0), d.charge) for d in ds)

    nreg      = length(regions)
    n_entries = length(cats) + show_charge + 2            # + nominal and net load lines
    n_cols    = cld(n_entries, 2)                         # two legend rows

    # Each subplot's top_margin is the space above its plot area, and the subplot title is
    # drawn at the top of that space. Small margins keep titles close to their plots and the
    # panels close together.
    panels = map(enumerate(regions)) do (i, region)
        last_panel = i == nreg
        p = plot(; title = region, titlefontsize = 12, ylabel = "GW",
                 xticks = _day_ticks(hrs), xlims = (first(hrs), last(hrs)),
                 xlabel = last_panel ? "Hour" : "",
                 grid = :y, gridalpha = 0.25, framestyle = :axes, legend = false,
                 tickfontsize = 8, guidefontsize = 11,
                 left_margin = 12mm, right_margin = 10mm,
                 top_margin = 1mm, bottom_margin = last_panel ? 3mm : 0mm)
        _dispatch_panel!(p, ds[i], hrs, cats; labels = false, show_charge = show_charge)
    end

    # Legend in its own blank panel below the plots, so it can never overlap the x label.
    # Its entries are drawn outside the panel's visible range, so only the legend shows.
    leg = plot(; framestyle = :none, grid = false, xticks = false, yticks = false,
               xlims = (0, 1), ylims = (0, 1), legend = :top, legend_column = n_cols,
               legendfontsize = 9, foreground_color_legend = nothing,
               top_margin = 0mm, bottom_margin = 2mm)
    off = [-2.0, -1.0]
    for cat in cats
        plot!(leg, off, [1.0, 1.0]; fillrange = 0, linewidth = 0, fillalpha = 0.9,
              seriescolor = get(DISPATCH_COLORS, cat, UNKNOWN_TECH_COLOR), label = cat)
    end
    show_charge && plot!(leg, off, [1.0, 1.0]; fillrange = 0, linewidth = 0, fillalpha = 0.45,
                         seriescolor = DISPATCH_COLORS["Battery"], label = "Battery Charging")
    plot!(leg, off, [1.0, 1.0]; color = :black, linewidth = 1.5, linestyle = :dash, label = "Nominal Load")
    plot!(leg, off, [1.0, 1.0]; color = :black, linewidth = 2, label = "Net Load")

    leg_frac = 0.07                                      # share of figure height for the legend
    heights  = vcat(fill((1 - leg_frac) / nreg, nreg), leg_frac)
    week_no  = week !== nothing ? week : div(first(hrs) - 1, 168) + 1
    p = plot(panels..., leg; layout = grid(nreg + 1, 1, heights = heights),
             size = (1500, 340 * nreg + 110),
             plot_title = "Regional Data Center Operations, Week $week_no",
             plot_titlefontsize = 15,
             plot_titlevspan = 0.035)                    # height share for the figure title

    if save
        mkpath(figuredir)
        fname = joinpath(figuredir, "dispatch_stack_h$(first(hrs)).png")
        savefig(p, fname)
        println("Saved: ", abspath(fname))
    end
    return p
end


# ======================================================================
# Annual generation mix by super-region
# ======================================================================

# Super-regions: display name => prefix of the model region names it contains
const SUPERREGIONS = ["Mid-Atlantic" => "PJM", "Texas" => "ERC", "West" => "WEC"]

# Scenario grid: name part (between underscores) => label.
# Matching is on whole "_"-separated parts, so "noexp" is never mistaken for "exp".
const FLEX_COLUMNS = ["noflex" => "No Flexibility", "spatial" => "Spatial", "temporal" => "Temporal"]
const GRID_ROWS    = ["noexp" => "Existing", "ep" => "Existing + Planned", "exp" => "Optimized Expansion"]

# Thousands separators for axis labels, e.g. 250000 -> "250,000"
_commas(y) = replace(string(round(Int, y)), r"(?<=\d)(?=(\d{3})+$)" => ",")
# Axis tick label: whole numbers with separators, one decimal for small fractional ticks
_tick(y) = (isinteger(y) || abs(y) >= 10) ? _commas(y) : string(round(y, digits = 1))

"""
    superregion_mix(outputdir; superregions=SUPERREGIONS)

Annual energy (GWh) by super-region and category (each BTM technology, "Grid", "NSE"),
summed from the regions in `generation_mix.csv`. Returns a DataFrame with columns
Super, Cat, GWh. Regions that match no super-region prefix are left out with a warning.
"""
function superregion_mix(outputdir::AbstractString; superregions = SUPERREGIONS)
    mix = CSV.read(joinpath(outputdir, "generation_mix.csv"), DataFrame)
    mix.Region   = string.(mix.Region)
    mix.Category = string.(mix.Category)
    mix.Source   = string.(mix.Source)
    mix = filter(:Region => !=("System"), mix)

    super_of(r) = (i = findfirst(p -> startswith(r, last(p)), superregions);
                   i === nothing ? missing : first(superregions[i]))
    mix.Super = super_of.(mix.Region)
    unmatched = unique(mix.Region[ismissing.(mix.Super)])
    isempty(unmatched) ||
        @warn "Regions not in any super-region (left out): $(join(unmatched, ", "))"
    mix = dropmissing(mix, :Super)

    mix.Cat = [c == "Grid" ? "Grid" : c == "Non-served energy" ? "NSE" : s
               for (c, s) in zip(mix.Category, mix.Source)]
    return combine(groupby(mix, [:Super, :Cat]), :Energy_GWh => sum => :GWh)
end

# Super-region × category matrix (GWh), missing combinations = 0
function _supermix_matrix(df, supers, cats)
    M = zeros(length(supers), length(cats))
    for row in eachrow(df)
        i = findfirst(==(row.Super), supers)
        j = findfirst(==(row.Cat), cats)
        (i === nothing || j === nothing) || (M[i, j] += row.GWh)
    end
    return M
end

# Stacked bars, one per super-region, into a new plot
function _supermix_bars(M, supers, cats; colors = [get(DISPATCH_COLORS, c, UNKNOWN_TECH_COLOR) for c in cats],
                        kwargs...)
    groupedbar(M; bar_position = :stack,
               label = permutedims(cats), color = permutedims(colors),
               linecolor = :white, linewidth = 0.5,
               xticks = (1:length(supers), supers),
               grid = :y, gridalpha = 0.25, framestyle = :axes, kwargs...)
end

"""
    plot_superregion_mix(outputdir; figuredir=outputdir, save=true, superregions=SUPERREGIONS)

Stacked bars of one scenario's annual generation mix (TWh) for each super-region:
BTM technologies, grid withdrawals and NSE, in the dispatch-plot colors.
Saved as `generation_mix_superregion.png` in `figuredir`.
"""
function plot_superregion_mix(outputdir::AbstractString; figuredir::AbstractString = outputdir,
                              save::Bool = true, superregions = SUPERREGIONS)
    df     = superregion_mix(outputdir; superregions = superregions)
    supers = first.(superregions)
    cats   = _order_categories(Set(df.Cat[df.GWh .> 0]))
    p = _supermix_bars(_supermix_matrix(df, supers, cats) ./ 1e3, supers, cats;   # GWh -> TWh
                       title = "Annual Generation Mix by Super-Region: $(_scenario_name(outputdir))",
                       ylabel = "Generation (TWh)", yformatter = _tick,
                       legend = :outertopright, legendfontsize = 9, titlefontsize = 13,
                       size = (1000, 600), left_margin = 12mm, right_margin = 6mm,
                       top_margin = 6mm, bottom_margin = 6mm)
    save && _save_fig(p, figuredir, "generation_mix_superregion.png")
    return p
end

_save_fig(p, figuredir, filename) = (mkpath(figuredir); f = joinpath(figuredir, filename);
                                     savefig(p, f); println("Saved: ", abspath(f)))

# Map each scenario to its (row, column) cell by matching whole "_"-separated name parts
function _place_scenarios(scenarios, rows, columns)
    cell = Dict{Tuple{Int,Int},String}()
    for sc in scenarios
        parts = split(sc, "_")
        i = findfirst(p -> first(p) in parts, rows)
        j = findfirst(p -> first(p) in parts, columns)
        (i === nothing || j === nothing) &&
            error("Can't place \"$sc\": its name needs one of $(first.(rows)) and one of $(first.(columns)) as _-separated parts.")
        haskey(cell, (i, j)) &&
            error("\"$(cell[(i, j)])\" and \"$sc\" both map to row \"$(last(rows[i]))\", column \"$(last(columns[j]))\".")
        cell[(i, j)] = sc
    end
    return cell
end

# Shared 3×3 (rows × columns) figure of stacked super-region bars with one legend strip.
# `mats[(i, j)]` is a super-region × category matrix already in display units.
# `total_label(x)` gives the text shown in each panel's top-right corner for the panel total x.
function _scenario_grid_figure(mats, supers, cats, colors, rows, columns;
                               ylabel, title, yformatter = _tick, total_label = x -> "")
    nr, nc = length(rows), length(columns)
    ymax = maximum(maximum(sum(M, dims = 2)) for M in values(mats))
    ylim = (0, 1.12 * ymax)                       # one scale for every panel; headroom for the total
    xlim = (0.4, length(supers) + 0.6)

    panels = Any[]                                # filled row by row, as Plots fills a grid
    for i in 1:nr, j in 1:nc
        common = (title = i == 1 ? last(columns[j]) : "", titlefontsize = 13,
                  ylabel = j == 1 ? "$(last(rows[i]))\n$ylabel" : "",
                  guidefontsize = 11, tickfontsize = 9, ylims = ylim, xlims = xlim,
                  yformatter = j == 1 ? yformatter : (_ -> ""),   # tick labels on the left column only
                  legend = false, top_margin = 2mm, bottom_margin = 2mm,
                  left_margin = j == 1 ? 6mm : 1mm, right_margin = 2mm)
        if haskey(mats, (i, j))
            p = _supermix_bars(mats[(i, j)], supers, cats; colors = colors, common...)
            # Total across all super-regions, in the top-right corner
            annotate!(p, xlim[2] - 0.05, 0.985 * ylim[2],
                      text(total_label(sum(mats[(i, j)])), 10, :right, :top))
            push!(panels, p)
        else
            p = plot(; framestyle = :none, common...)
            annotate!(p, sum(xlim) / 2, ylim[2] / 2, text("no scenario", 10, :grey))
            push!(panels, p)
        end
    end

    # Legend strip along the bottom (entries drawn off-screen so only the legend shows)
    leg = plot(; framestyle = :none, grid = false, xticks = false, yticks = false,
               xlims = (0, 1), ylims = (0, 1), legend = :top, legend_column = length(cats),
               legendfontsize = 10, foreground_color_legend = nothing)
    for (c, col) in zip(cats, colors)
        plot!(leg, [-2.0, -1.0], [1.0, 1.0]; fillrange = 0, linewidth = 0, seriescolor = col, label = c)
    end

    # Layout: panels (left column a little wider for its axis labels) over the legend strip
    leg_frac = 0.06
    lay = grid(2, 1, heights = [1 - leg_frac, leg_frac])
    lay[1, 1] = grid(nr, nc, widths = vcat(0.36, fill(0.64 / (nc - 1), nc - 1)))
    return plot(panels..., leg; layout = lay, size = (1500, 1250),
                plot_title = title, plot_titlefontsize = 16, plot_titlevspan = 0.035)
end

"""
    plot_superregion_mix_grid(scenarios; outroot="outputs", figuredir="figures",
                              filename="generation_mix_superregion_grid.png",
                              superregions=SUPERREGIONS, columns=FLEX_COLUMNS, rows=GRID_ROWS)

3×3 figure of super-region generation mixes (TWh). Columns are flexibility cases and rows
are grid-capacity cases, placed by matching whole "_"-separated parts of each scenario name
against `columns` and `rows`. All panels share one y-axis scale so bar heights are
comparable, and one legend runs along the bottom. Saved to `figuredir/filename`.
"""
function plot_superregion_mix_grid(scenarios; outroot::AbstractString = "outputs",
                                   figuredir::AbstractString = "figures",
                                   filename::AbstractString = "generation_mix_superregion_grid.png",
                                   superregions = SUPERREGIONS,
                                   columns = FLEX_COLUMNS, rows = GRID_ROWS, save::Bool = true)
    supers = first.(superregions)
    cell   = _place_scenarios(scenarios, rows, columns)
    data   = Dict(k => superregion_mix(joinpath(outroot, sc); superregions = superregions) for (k, sc) in cell)

    present = Set{String}()
    for df in values(data)
        union!(present, df.Cat[df.GWh .> 0])
    end
    cats   = _order_categories(present)
    colors = [get(DISPATCH_COLORS, c, UNKNOWN_TECH_COLOR) for c in cats]
    mats   = Dict(k => _supermix_matrix(df, supers, cats) ./ 1e3 for (k, df) in data)   # GWh -> TWh

    p = _scenario_grid_figure(mats, supers, cats, colors, rows, columns;
                              ylabel = "Generation (TWh)",
                              title = "Annual Generation Mix by Flexibility and Grid Expansion",
                              total_label = x -> "Total: $(round(x, digits = 1)) TWh")
    save && _save_fig(p, figuredir, filename)
    return p
end

# ======================================================================
# Annualized costs by super-region
# ======================================================================

# Cost columns in costs_by_region.csv => legend label, in stacking order (bottom → top)
const COST_TYPES = ["Inv_and_FOM_Cost"  => "Investment + Fixed O&M",
                    "BTM_Variable_Cost" => "BTM Variable",
                    "Grid_Procurement"  => "Grid Procurement",
                    "Non_Served_Energy" => "Non-Served Energy"]
# Grid and NSE reuse their dispatch colors
const COST_COLORS = Dict("Investment + Fixed O&M" => "#1F3A5F",   # dark navy
                         "BTM Variable"           => "#F28E2B",   # orange
                         "Grid Procurement"       => DISPATCH_COLORS["Grid"],
                         "Non-Served Energy"      => DISPATCH_COLORS["NSE"])

"""
    superregion_costs(outputdir; superregions=SUPERREGIONS)

Annualized cost (\$) by super-region (rows, in `superregions` order) and cost type (columns,
in COST_TYPES order), summed from the regions in `costs_by_region.csv`.
"""
function superregion_costs(outputdir::AbstractString; superregions = SUPERREGIONS)
    cost = CSV.read(joinpath(outputdir, "costs_by_region.csv"), DataFrame)
    cost.Region = string.(cost.Region)
    cost = filter(:Region => !=("Total"), cost)
    M = zeros(length(superregions), length(COST_TYPES))
    unmatched = String[]
    for row in eachrow(cost)
        i = findfirst(p -> startswith(row.Region, last(p)), superregions)
        i === nothing && (push!(unmatched, row.Region); continue)
        for (j, (col, _)) in enumerate(COST_TYPES)
            M[i, j] += row[col]
        end
    end
    isempty(unmatched) ||
        @warn "Regions not in any super-region (left out): $(join(unmatched, ", "))"
    return M
end

"""
    plot_superregion_costs(outputdir; figuredir=outputdir, save=true, superregions=SUPERREGIONS)

Stacked bars of one scenario's annualized cost (\$B per year) by type for each super-region.
Saved as `costs_superregion.png` in `figuredir`.
"""
function plot_superregion_costs(outputdir::AbstractString; figuredir::AbstractString = outputdir,
                                save::Bool = true, superregions = SUPERREGIONS)
    supers = first.(superregions)
    labels = last.(COST_TYPES)
    p = _supermix_bars(superregion_costs(outputdir; superregions = superregions) ./ 1e9, supers, labels;
                       colors = [COST_COLORS[l] for l in labels],
                       title = "Annualized Cost by Super-Region: $(_scenario_name(outputdir))",
                       ylabel = "Annualized Cost (\$B)", yformatter = _tick,
                       legend = :outertopright, legendfontsize = 9, titlefontsize = 13,
                       size = (1000, 600), left_margin = 12mm, right_margin = 6mm,
                       top_margin = 6mm, bottom_margin = 6mm)
    save && _save_fig(p, figuredir, "costs_superregion.png")
    return p
end

"""
    plot_superregion_cost_grid(scenarios; outroot="outputs", figuredir="figures",
                               filename="costs_superregion_grid.png",
                               superregions=SUPERREGIONS, columns=FLEX_COLUMNS, rows=GRID_ROWS)

Same 3×3 layout as `plot_superregion_mix_grid`, with each super-region's annualized cost
(\$B per year) stacked by type: investment + fixed O&M, BTM variable, grid procurement and
non-served energy. All panels share one y-axis scale. Cost types that are zero in every
scenario are left out. Saved to `figuredir/filename`.
"""
function plot_superregion_cost_grid(scenarios; outroot::AbstractString = "outputs",
                                    figuredir::AbstractString = "figures",
                                    filename::AbstractString = "costs_superregion_grid.png",
                                    superregions = SUPERREGIONS,
                                    columns = FLEX_COLUMNS, rows = GRID_ROWS, save::Bool = true)
    supers = first.(superregions)
    cell   = _place_scenarios(scenarios, rows, columns)
    mats   = Dict(k => superregion_costs(joinpath(outroot, sc); superregions = superregions) ./ 1e9
                  for (k, sc) in cell)                                   # $ -> $B

    keep   = [any(any(!=(0), M[:, j]) for M in values(mats)) for j in 1:length(COST_TYPES)]
    labels = last.(COST_TYPES)[keep]
    mats   = Dict(k => M[:, keep] for (k, M) in mats)

    p = _scenario_grid_figure(mats, supers, labels, [COST_COLORS[l] for l in labels], rows, columns;
                              ylabel = "Annualized Cost (\$B)",
                              title = "Annualized Cost by Flexibility and Grid Expansion",
                              total_label = x -> "Total: \$$(round(x, digits = 1))B")
    save && _save_fig(p, figuredir, filename)
    return p
end

# ======================================================================
# Annual emissions by super-region
# ======================================================================

# region_summary.csv columns => legend label, in stacking order (bottom → top)
const EMISSION_TYPES = ["BTM_Emissions_tonnes"  => "BTM (Scope 1)",
                        "Grid_Emissions_tonnes" => "Grid (Scope 2)"]
# BTM uses the cost figure's "BTM Variable" orange, grid uses the grid green
const EMISSION_COLORS = Dict("BTM (Scope 1)"  => COST_COLORS["BTM Variable"],
                             "Grid (Scope 2)" => DISPATCH_COLORS["Grid"])

"""
    superregion_emissions(outputdir; superregions=SUPERREGIONS)

Annual emissions (tonnes) by super-region (rows, in `superregions` order) and source
(columns, in EMISSION_TYPES order: BTM Scope 1, grid Scope 2), summed from the regions in
`region_summary.csv`.
"""
function superregion_emissions(outputdir::AbstractString; superregions = SUPERREGIONS)
    reg = CSV.read(joinpath(outputdir, "region_summary.csv"), DataFrame)
    reg.Region = string.(reg.Region)
    missing_cols = [c for (c, _) in EMISSION_TYPES if !(c in names(reg))]
    isempty(missing_cols) ||
        error("$(joinpath(outputdir, "region_summary.csv")) has no column(s) $(join(missing_cols, ", ")). " *
              "Re-run postprocess_results with df_grid_emis to add grid emissions.")
    reg = filter(:Region => !=("System"), reg)
    M = zeros(length(superregions), length(EMISSION_TYPES))
    unmatched = String[]
    for row in eachrow(reg)
        i = findfirst(p -> startswith(row.Region, last(p)), superregions)
        i === nothing && (push!(unmatched, row.Region); continue)
        for (j, (col, _)) in enumerate(EMISSION_TYPES)
            M[i, j] += row[col]
        end
    end
    isempty(unmatched) ||
        @warn "Regions not in any super-region (left out): $(join(unmatched, ", "))"
    return M
end

"""
    plot_superregion_emissions(outputdir; figuredir=outputdir, save=true, superregions=SUPERREGIONS)

Stacked bars of one scenario's annual emissions (Mt CO2) for each super-region, split into
BTM (Scope 1) and grid (Scope 2). Saved as `emissions_superregion.png` in `figuredir`.
"""
function plot_superregion_emissions(outputdir::AbstractString; figuredir::AbstractString = outputdir,
                                    save::Bool = true, superregions = SUPERREGIONS)
    supers = first.(superregions)
    labels = last.(EMISSION_TYPES)
    p = _supermix_bars(superregion_emissions(outputdir; superregions = superregions) ./ 1e6, supers, labels;
                       colors = [EMISSION_COLORS[l] for l in labels],
                       title = "Annual Emissions by Super-Region: $(_scenario_name(outputdir))",
                       ylabel = "Emissions (Mt CO2)", yformatter = _tick,
                       legend = :outertopright, legendfontsize = 9, titlefontsize = 13,
                       size = (1000, 600), left_margin = 12mm, right_margin = 6mm,
                       top_margin = 6mm, bottom_margin = 6mm)
    save && _save_fig(p, figuredir, "emissions_superregion.png")
    return p
end

"""
    plot_superregion_emissions_grid(scenarios; outroot="outputs", figuredir="figures",
                                    filename="emissions_superregion_grid.png",
                                    superregions=SUPERREGIONS, columns=FLEX_COLUMNS, rows=GRID_ROWS)

Same 3×3 layout as `plot_superregion_mix_grid`, with each super-region's annual emissions
(Mt CO2) stacked into BTM (Scope 1) and grid (Scope 2), and the total across super-regions
in each panel's top-right corner. All panels share one y-axis scale. Saved to
`figuredir/filename`.
"""
function plot_superregion_emissions_grid(scenarios; outroot::AbstractString = "outputs",
                                         figuredir::AbstractString = "figures",
                                         filename::AbstractString = "emissions_superregion_grid.png",
                                         superregions = SUPERREGIONS,
                                         columns = FLEX_COLUMNS, rows = GRID_ROWS, save::Bool = true)
    supers = first.(superregions)
    cell   = _place_scenarios(scenarios, rows, columns)
    mats   = Dict(k => superregion_emissions(joinpath(outroot, sc); superregions = superregions) ./ 1e6
                  for (k, sc) in cell)                                   # tonnes -> Mt
    labels = last.(EMISSION_TYPES)

    p = _scenario_grid_figure(mats, supers, labels, [EMISSION_COLORS[l] for l in labels], rows, columns;
                              ylabel = "Emissions (Mt CO2)",
                              title = "Annual Emissions by Flexibility and Grid Expansion",
                              total_label = x -> "Total: $(round(x, digits = 1)) Mt")
    save && _save_fig(p, figuredir, filename)
    return p
end





