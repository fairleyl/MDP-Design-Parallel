using StatsPlots
using Serialization
using IJulia
using JuMP, Gurobi
using SharedArrays
using ProgressMeter
import Base.copy
import MultiObjectiveAlgorithms as MOA #Must be the fairleyl fork for numerical stability!

############################
#Cartesian Product Functions 
############################

"Rough cartesian product with no nice concatenation"
function roughCartProd(as,bs)
    return [[a,b] for a in as for b in bs]
end

"""
    cartProd(as,bs)
Returns set cartesian product. 
If both arrays have singleton elements, they get concatenated
If one array has array elements and the other has singletons, those arrays will be concatenated
If both have array elements, those arrays get concatenated
"""
function cartProd(as, bs)
    return [[a;b] for a in as for b in bs]
end

"""
    repCartesianProduct(A)
Repeated cartesian product for generic sets 
A is an array of arrays to be treated as sets
"""
function repCartesianProduct(A; knapsackValues = 0, knapsackBudgets = Inf)
    N = length(A)
    if N == 1
        return [[a] for a in A[1]]
    end
    K = length(knapsackBudgets)

    #find products of first two sets
    subProds = cartProd(A[1],A[2])

    #iteratively construct repeated products, ignoring tuples that violate constraints
    for i in 3:N
        newSubProds = cartProd(subProds, A[i])
        subProds = newSubProds
    end

    return subProds
end

#######################################
#Struct and functions for problemParams 
#######################################


"Represents a component"
mutable struct Component 
    #Long-run costs
    c::Float64 #Usage cost 
    r::Float64 #Repair costs 

    #Stochastics
    alpha::Float64 #Degradation rate 
    tau::Float64 #Repair rate 

    #Knapsack values 
    knapsack::Vector{Float64} #Vector of knapsack values 
end 

"Represents overall problem parameters, before computing bounds M"
mutable struct ProblemParamsPreM 
    componentSet::Vector{Vector{Component}} #Structure s.t. ComponentSet[i][j] = jth Component of subsystem i 
    knapsackBudgets::Vector{Float64} #Knapsack Budgets
end

"Constructs componentSet (Vector{Vector{Component}}) from data (Vector{Vector{...}} for each field c,r,alpha,tau,knapsack)"
function componentSet(cs, rs, alphas, taus, knapsacks)
    try
        Is = [length.(cs),length.(rs), length.(alphas), length.(taus), length.(knapsacks)]
        for a in 1:4
            @assert(Is[a]==Is[a+1])
        end

        I = length(cs)
        J = length.(cs)

        knapsackLengths = [length(knapsacks[i][j]) for i in 1:I for j in 1:J[i]]
        for a in 1:(sum(J)-1)
            @assert(knapsackLengths[a]==knapsackLengths[a+1])
        end
    catch
        throw(DomainError(0, "Invalid dimensions"))
    end
    
    I = length(cs)
    J = length.(cs)
    componentSet = [[Component(cs[i][j], rs[i][j], alphas[i][j], taus[i][j], knapsacks[i][j]) for j in 1:J[i]] for i in 1:I]

    return componentSet
end

"Selects a subset of a given component set"
function subComponentSet(componentSet::Vector{Vector{Component}}, indices)
    return [[componentSet[i]] for i in indices]
end 

"Represents overall problem parameters, AFTER computing and INCLUDING bounds"
mutable struct ProblemParamsPostM 
    componentSet::Vector{Vector{Component}} #Structure s.t. ComponentSet[i][j] = jth Component of subsystem i 
    knapsackBudgets::Vector{Float64} #Knapsack Budgets
    M::Vector{Vector{Int64}} #M[i][j] gives max number of copies component type j in subsystem i
end

"Compute upper bound of copies M, given problem parameters struct"
function maxCopies(probParams::ProblemParamsPreM)
    (; componentSet, knapsackBudgets) = probParams
    I = length(componentSet)
    J = [length(componentSet[i]) for i in 1:I]
    K = length(knapsackBudgets)

    model = direct_model(Gurobi.Optimizer(GRB_ENV))
    set_optimizer_attribute(model, "OutputFlag", 0)

    @variable(model, x[i = 1:I, j=1:J[i]] >= 0, Int)
    for k in 1:K
        @constraint(model, sum(componentSet[i][j].knapsack[k]*x[i,j] for i in 1:I for j in 1:J[i]) <= knapsackBudgets[k])
    end 
    for i in 1:I
        @constraint(model, sum(x[i,j] for j in 1:J[i]) >= 1)
    end

    M = [fill(0, J[i]) for i in 1:I]
    for i in 1:I 
        for j in 1:J[i]
            @objective(model,
                       Max,
                       x[i,j])
            optimize!(model)
            M[i][j] = objective_value(model)
        end
    end

    return M
end 

"Construct ProblemParamsPostM from components and budgets passed seperately" 
function ProblemParamsPostM(componentSet, knapsackBudgets)
    #check validity of knapsack dimensions
    K = length(knapsackBudgets)
    for subSys in componentSet
        for comp in subSys
            if length(comp.knapsack)!=K
                throw(DomainError(componentSet, "Invalid Knapsack Dimensions"))
            end
        end
    end

    M = maxCopies(ProblemParamsPreM(componentSet, knapsackBudgets))

    return ProblemParamsPostM(componentSet, knapsackBudgets, M)
end

"Construct ProblemParamsPostM from ProblemParamsPreM struct" 
function ProblemParamsPostM(probParams::ProblemParamsPreM)
    (; componentSet, knapsackBudgets) = probParams
    return ProblemParamsPostM(componentSet, knapsackBudgets)
end

"Represents the design for a single compartment"
mutable struct CompartmentDesign
    componentSet::Vector{Component} #vector of component types
    M::Vector{Int64} #number of each component type
end 

"Represents the design of a system"
mutable struct SystemDesign
    componentSet::Vector{Vector{Component}} #vector vector of component types
    M::Vector{Vector{Int64}} # vector vector of number of copies of component
end 

"Converts a SystemDesign struct to a ProblemParamsPostM struct with dummy knapsack values"
function SystemDesignToProblemParamsPostM(sysDesign::SystemDesign)
    (; componentSet, M) = sysDesign
    return ProblemParamsPostM(componentSet, Inf, M)
end


#######################################################
#Compartment Functions                                #
#######################################################

"Construct homogeneous (single component type) compartment state space"
function enumerateCompStatesHomog(N)
    stateSpace = [[0,0]]
    for i in 1:N
        append!(stateSpace, [[j, i - j] for j in 0:i])
    end
    return stateSpace
end

"Construct compartment state space, where A describes number of each component"
function enumerateCompStates(A)
    B = [enumerateCompStatesHomog(A[i]) for i in eachindex(A)]

    return repCartesianProduct(B)
end

"Calculates the vector of knapsack values for a given compartment state
v is a (partial) compartment state 
A is a vector of maximum number of each component
knapsackValues is a vector of vectors of floats such that knapsackValues[j][l] gives
    the knapsack contribution of component type j to constraint l"
function compStateKnapsackValue(v, M, knapsackValues)
    J = length(v)
    L = length(knapsackValues[1])
    numExist = [M[j] - v[j][2] for j in 1:J]
    return [sum(knapsackValues[j][l]*numExist[j] for j in 1:J) for l in 1:L]
end


"Constructs constrained compartment state space
Version 1: 
Mi is a vector of integers describing the maximum number of each component
knapsackValues is a vector of vectors of floats for each component
knapsackBudgets are the limits

Version 2:
Mi is a vector of integers describing the maximum number of each component
i is the identifier for which compartment we're considering
knapsackValues is a vector of vectors of vectors of floats for each component 
    (e.g. knapsackValues[i][j][l] gives the contribution to the lth constraint of component type j in subsystem i)
knapsackBudgets are the limits"
function enumerateCompStatesConstrained(Mi, knapsackValues, knapsackBudgets)
    B = [enumerateCompStatesHomog(Mi[j]) for j in eachindex(Mi)]

    J = length(B)
    if J == 1
        return [[b] for b in B[1]]
    end

    L = length(knapsackBudgets)
    InfList = [Inf for l in 1:L]

    #find products of first two sets
    subProds = roughCartProd(B[1],B[2])

    #erase all tuples that violate knapsack constraints
    subProds = [v for v in subProds if knapsackBudgets == Inf || knapsackBudgets == InfList || prod(compStateKnapsackValue(v, Mi, knapsackValues) .<= knapsackBudgets)]

    #iteratively construct repeated products, ignoring tuples that violate constraints
    for j in 3:J
        newSubProds = cartProd(subProds, [[b] for b in B[j]])
        newSubProdsChecked = [v for v in newSubProds if knapsackBudgets == Inf || knapsackBudgets == InfList || prod(compStateKnapsackValue(v, Mi, knapsackValues) .<= knapsackBudgets)]
        subProds = newSubProdsChecked
    end

    return subProds
end

function enumerateCompStatesConstrained(Mi, i, knapsackValues, knapsackBudgets)
    B = [enumerateCompStatesHomog(Mi[j]) for j in eachindex(Mi)]
    I = length(knapsackValues)
    Js = [length(knapsackValues[i]) for i in 1:I]
    J = length(B)
    if J == 1
        return [[b] for b in B[1]]
    end

    L = length(knapsackBudgets)
    InfList = [Inf for l in 1:L] 
    partialCompStates = [[v1,v2] for v1 in B[1] for v2 in B[2] if knapsackBudgets == Inf || knapsackBudgets == InfList || prod(compStateKnapsackValue([v1,v2], Mi, knapsackValues[i]) .<= knapsackBudgets .- [sum(minimum([knapsackValues[iPrime][j][l] for j in 1:Js[iPrime]]) for iPrime in 1:I if iPrime != i; init = 0) for l in 1:L])]

    #iteratively construct repeated products, ignoring tuples that violate constraints
    for j in 3:J
        partialCompStates = [[v1;[v2]] for v1 in partialCompStates for v2 in B[j] if knapsackBudgets == Inf || knapsackBudgets == InfList || prod(compStateKnapsackValue([v1;[v2]], Mi, knapsackValues[i]) .<= knapsackBudgets .- [sum(minimum([knapsackValues[iPrime][j][l] for j in 1:Js[iPrime]]) for iPrime in 1:I if iPrime != i; init = 0) for l in 1:L])]
    end

    return partialCompStates
end

"Construct feasible compartment action space for one type of component in a given state
Supports passing max values Mi, knapsackValues and knapsackBudgets to do constrained enumeration 
The default ``knapsackBudgets = Inf'' bypasses this functionality"
function enumerateFeasibleCompActionsHomog(v, j; Mi = Inf, knapsackValues = 0, knapsackBudgets = Inf)
    InfList = [Inf for l in eachindex(knapsackBudgets)]
    if knapsackBudgets == Inf || knapsackBudgets == InfList
        return [jPrime for jPrime in 0:v[j][2]]
    end

    remainingBudgets = knapsackBudgets .- compStateKnapsackValue(v, Mi, knapsackValues)
    maxRepairs = minimum(Int.(floor.(remainingBudgets ./ [knapsackValues[j][l] for l in 1:length(knapsackBudgets)])))
    return [jPrime for jPrime in 0:min(v[j][2],maxRepairs)]
end

"Construct feasible compartment action space for a given state"
function enumerateFeasibleCompActions(v)
    B = [enumerateFeasibleCompActionsHomog(v,j) for j in 1:length(v)]
    return repCartesianProduct(B)
end

function padPartialCompAction(b, diff)
    return [b; [0 for jPrime in 1:diff]]
end 

"Construct feasible compartment action space for a given state, given knapsack constraints
Version with args (v,Mi,knapsackValues,knapsackBudgets) does not consider other compartments, and knapsackValues is Vector{Vector{Float64}}
Version with args (v,i,Mi,knapsackValues,knapsackBudgets) considers other compartments when checking feasibility
    As such, the version takes knapsackValues as Vector{Vector{Vector{Float64}}}"

function enumerateFeasibleCompActionsConstrained(v, Mi, knapsackValues, knapsackBudgets)
    J = length(v)
    compActionSpaces = [enumerateFeasibleCompActionsHomog(v,j; Mi = Mi, knapsackValues = knapsackValues, knapsackBudgets = knapsackBudgets) for j in 1:J]

    if J == 1
        return [[b] for b in compActionSpaces[1]]
    end

    InfList = [Inf for l in eachindex(knapsackBudgets)]

    partialActions = cartProd(compActionSpaces[1], compActionSpaces[2])
    partialActions = [b for b in partialActions if knapsackBudgets == Inf || knapsackBudgets == InfList || prod(compStateKnapsackValue(postActionCompState(v,[b; [0 for jPrime in 1:(J-2)]]), Mi, knapsackValues) .<= knapsackBudgets)]
    for j in 3:J
        newPartialActions = cartProd(partialActions, compActionSpaces[j])
        newPartialActionsChecked = [b for b in newPartialActions if knapsackBudgets == Inf || knapsackBudgets == InfList || prod(compStateKnapsackValue(postActionCompState(v,[b; [0 for jPrime in 1:(J-j)]]), Mi, knapsackValues) .<= knapsackBudgets)]
        partialActions = newPartialActionsChecked
    end
    return partialActions
end

#TODO: Make this work
function enumerateFeasibleCompActionsConstrained(v, i, Mi, knapsackValues, knapsackBudgets)
    J = length(v)
    compActionSpaces = [enumerateFeasibleCompActionsHomog(v,j; Mi = Mi, knapsackValues = knapsackValues[i], knapsackBudgets = knapsackBudgets) for j in 1:J]
    I = length(knapsackValues)
    Js = [length(knapsackValues[i]) for i in 1:I]
    L = length(knapsackBudgets)
    if J == 1
        return [[b] for b in compActionSpaces[1]]
    end

    InfList = [Inf for l in eachindex(knapsackBudgets)]

    partialActions = cartProd(compActionSpaces[1], compActionSpaces[2])
    partialActions = [b for b in partialActions if knapsackBudgets == Inf || knapsackBudgets == InfList || prod(compStateKnapsackValue(postActionCompState(v,[b; [0 for jPrime in 1:(J-2)]]), Mi, knapsackValues[i]) .<= knapsackBudgets .- [sum(minimum([knapsackValues[iPrime][j][l] for j in 1:Js[iPrime]]) for iPrime in 1:I if iPrime != i; init = 0) for l in 1:L])]
    for j in 3:J
        newPartialActions = cartProd(partialActions, compActionSpaces[j])
        newPartialActionsChecked = [b for b in newPartialActions if knapsackBudgets == Inf || knapsackBudgets == InfList || prod(compStateKnapsackValue(postActionCompState(v,[b; [0 for jPrime in 1:(J-j)]]), Mi, knapsackValues[i]) .<= knapsackBudgets .- [sum(minimum([knapsackValues[iPrime][j][l] for j in 1:Js[iPrime]]) for iPrime in 1:I if iPrime != i; init = 0) for l in 1:L])]
        partialActions = newPartialActionsChecked
    end
    return partialActions
end

"Returns compartment post-action state"
function postActionCompState(v, b)
    J = length(v)
    vPrime = deepcopy(v)
    for j in 1:J
        vPrime[j] = vPrime[j] .+ (b[j] .* [1, -1])
    end
    return vPrime
end

"Calculate the vector cost rate of a compartment state under zero action, assuming components are sorted by cost"
function compCostRate(v, design::CompartmentDesign)
    (; componentSet, M) = design
    J = length(M)
    costRate = [sum(v[j][1]*componentSet[j].r for j in 1:J), 0.0]

    healthy = false
    for j in 1:J
        if M[j] - sum(v[j]) > 0
            healthy = true
            costRate += [componentSet[j].c,0.0]
            break
        end
    end

    if !healthy
        costRate = costRate .+ [0.0, 1]
    end

    return costRate
end

"Calculate the vector cost rate of a compartment state under any action, assuming components are sorted by cost"
function compCostRate(v,b,design::CompartmentDesign)
    return compCostRate(postActionCompState(v,b), design)
end

"Calculates chained action for one comp state, given a comp policy"
function compActionSequencer(v, compPolicy)
    J = length(v)
    bOut = fill(0, J)
    vPrime = deepcopy(v)
    b = compPolicy[vPrime]
    while b != fill(0, J)
        bOut = bOut .+ b
        vPrime = postActionCompState(vPrime, b)
        try
            b = compPolicy[vPrime]
        catch
            break
        end
    end

    return bOut
end

"Returns a compartment policy, given state-action frequencies for compartment problem"
function compPolicyFromFreqs(f, compStateActionSpace, vbToInt)
    policy = Dict()
    for vb in compStateActionSpace
        if f[vbToInt[vb]] > 0
            policy[vb[1]] = vb[2]
        end
    end

    return policy
end

"""Returns a seqeunced coherent compartment policy, given a compartment policy"""
function compPolicySequencer(compPolicy)
    newPolicy = Dict()
    stateSpace = keys(compPolicy)
    for v in stateSpace
        newPolicy[v] = compActionSequencer(v, compPolicy)
    end

    return newPolicy
end

"""Returns the compartment q matrix and reverse neighbourhood given a compartment design, its state space, and state-action space"""
function qComp(compDesign::CompartmentDesign, compStateSpace, compStateActionSpace, vbToInt;goalTime = Inf, speak = false)
    if time() > goalTime
        return Dict()
    end

    (; componentSet, M) = compDesign
    J = length(M)
    q = Dict()
    revHood = Dict()

    stateSpace = compStateSpace
    for v in stateSpace 
        revHood[v] = []
    end
    n = 0

    for vb in compStateActionSpace

        v = vb[1]
        b = vb[2]
        vbInt = vbToInt[vb]
        vPost = postActionCompState(v,b)
        # if explicit
        #     for sPrime in stateSpace
        #         q[s,a,sPrime] = 0.0
        #     end
        # end

        total = 0.0
        for j in 1:J
            sRepSucc = deepcopy(vPost)
            sRepSucc[j] .+= [-1,0]
            sRepFail = deepcopy(vPost)
            sRepFail[j] .+= [-1,1]
            sDeg = deepcopy(vPost)
            sDeg[j] .+= [0,1]

            tau = componentSet[j].tau
            alpha = componentSet[j].alpha
            if vPost[j][1] > 0
                q[vbInt,sRepSucc] = tau*vPost[j][1]
                total += tau*vPost[j][1]
                push!(revHood[sRepSucc], vbInt)

                if (v != sRepFail)
                    q[vbInt,sRepFail] = alpha*vPost[j][1]
                    total += alpha*vPost[j][1]
                    push!(revHood[sRepFail], vbInt)
                end
            end


            if (M[j] - sum(vPost[j])) > 0
                q[vbInt,sDeg] = (M[j] - sum(vPost[j]))*alpha
                total += (M[j] - sum(vPost[j]))*alpha
                push!(revHood[sDeg], vbInt)
            end 
        end

        q[vbInt,v] = -total
        push!(revHood[v], vbInt)
        
        timeLeft = goalTime - time()
        if timeLeft < 0
            return Dict(), Dict()
        end
    end 
    return q, revHood
end

#The following functions break up the compartment LP into smaller functions
"""Sets the model's optimiser attributes, as commonly used across most of our problems"""
function setOptimiserAttributesCustom!(model, memLim, threads, careful; output = 0, method = -1, concurrentMethod = -1, nodeMethod = -1, coverCuts = -1, cuts = -1)
    set_optimizer_attribute(model, "OutputFlag", output)
    set_optimizer_attribute(model, "Threads", threads)
    set_optimizer_attribute(model, "Method", method)
    set_optimizer_attribute(model, "ConcurrentMethod", concurrentMethod)
    set_optimizer_attribute(model, "NodeMethod", nodeMethod)
    set_optimizer_attribute(model, "SoftMemLimit", memLim)
    set_optimizer_attribute(model, "CoverCuts", coverCuts)
    set_optimizer_attribute(model, "Cuts", cuts)
    #set_optimizer_attribute(model, "NoRelHeurWork", noRelHeurWork)
    if careful
        set_optimizer_attribute(model, "Quad", 1)
        set_optimizer_attribute(model, "FeasibilityTol", 1e-9)
        set_optimizer_attribute(model, "OptimalityTol", 1e-9)
        set_optimizer_attribute(model, "MarkowitzTol", 0.999)
        set_optimizer_attribute(model, "IntegralityFocus", 1)
    end
end

"""Returns compartment state space, state-action space, integer assignments for each state-action, and number of state-actions, given a design M"""
function constructCompSpaces(M, speak)
    compStateSpace = enumerateCompStates(M)
    compStateActionSpace = []
    vbToInt = Dict()
    n = 1
    for v in compStateSpace
        actionSpace = enumerateFeasibleCompActions(v)
        for b in actionSpace
            push!(compStateActionSpace, [v,b])
            vbToInt[[v,b]] = n
            n += 1
        end 
    end
    n -= 1

    if speak
        println("State-Action Space Constructed")
        print(length(subStateActionSpace))
        println(" variables")
    end

    return compStateSpace, compStateActionSpace, vbToInt, n
end

"""Returns a Pareto front of solutions, given a compartment design and set of penalty values"""
function compMdpLP_fixedPs(compDesign::CompartmentDesign, ps; speak = false, careful = true, timeLimit = Inf, memLim = 12, forceCoherence = false, threads = 4)
    goalTime = Inf
    if timeLimit < Inf 
        goalTime = time() + timeLimit 
    end

    (;M) = compDesign

    #start LP model and set attributes
    model = direct_model(Gurobi.Optimizer(GRB_ENV))
    setOptimiserAttributesCustom!(model, memLim, threads, careful)

    compStateSpace, compStateActionSpace, vbToInt, n = constructCompSpaces(M, speak)
    
    if goalTime < time()
        return "TimeOut", [], []
    end

    #define state-action frequency variables 
    @variable(model, f[1:n] >= 0, start = 0.0)

    #obtain q values and reverse neighbourhood
    qMat, revHood = qComp(compDesign, compStateSpace, compStateActionSpace, vbToInt; goalTime = goalTime)

    if speak
        println("q loaded")
        print(length(keys(qMat)))
        println(" values")
    end 

    if goalTime < time()
        return "TimeOut", [], []
    end

    #obtain cost matrix
    cMat = Dict()
    for vb in compStateActionSpace
        cMat[vbToInt[vb]] = compCostRate(vb[1],vb[2], compDesign)
    end

    if goalTime < time()
        return "TimeOut", [], []
    end

    #add all constraints
    for vPrime in compStateSpace 
        @constraint(model, sum(qMat[vbInt,vPrime]*f[vbInt] for vbInt in revHood[vPrime]) == 0)
        if goalTime < time()
            return "TimeOut", [], []
        end
    end

    @constraint(model, sum(f[i] for i in 1:n) == 1)

    #initialise output arrays for BO optimisation
    opCosts = []
    rels = []
    policies = []

    optimize!(model) #get any feasible solution

    #set_optimizer_attribute(model, "Method", 3)
    #set_optimizer_attribute(model, "ConcurrentMethod", 3)

    for p in ps
        if speak
            println(p)
        end
        t = goalTime - time()
        if  t < 0
            return "TimeOut", opCosts, rels
        else
            set_time_limit_sec(model, t)
        end

        @objective(model,
        Min,
        sum((cMat[vbInt][1] + p*cMat[vbInt][2])*f[vbInt] for vbInt in 1:n))

        optimize!(model)
        y = all_variables(model)
        y_solution = value.(y)
        set_start_value.(y, y_solution)

        policy = compPolicyFromFreqs(value.(f), compStateActionSpace, vbToInt)
        opCost = sum(cMat[vbInt][1]*value(f[vbInt]) for vbInt in 1:n)
        reliability = log(sum((cMat[vbInt][2])*value(f[vbInt]) for vbInt in 1:n)) 

        if forceCoherence 
            policySeq = compPolicySequencer(policy)
            if policy != policySeq
                opCost, reliability = compMdpPELP(vbToInt, qMat, revHood, cMat, policySeq)
                policy = policySeq
            end
        end 

        if policies == [] || policy != last(policies)
            push!(opCosts, opCost)
            push!(rels, reliability)
            push!(policies, policy)
        end
    end

    return "Success", opCosts, rels, policies
end

"""Returns a Pareto front of solutions, given a compartment design. Default MOA solver is Dichotomy"""
function compMdpLP_MOA(compDesign::CompartmentDesign; speak = false, careful = true, timeLimit = Inf, memLim = 12, forceCoherence = false, threads = 4, moaAlg = MOA.Dichotomy, solutionLimit = Inf)
    goalTime = Inf
    if timeLimit < Inf 
        goalTime = time() + timeLimit 
    end

    (;M) = compDesign

    #start LP model and set attributes
    model = JuMP.Model(() -> MOA.Optimizer(Gurobi.Optimizer))
    set_attribute(model, MOA.Algorithm(), moaAlg())
    if solutionLimit < Inf
        set_attribute(model, MOA.SolutionLimit(), solutionLimit)
    end

    #model = direct_model(Gurobi.Optimizer(GRB_ENV))
    setOptimiserAttributesCustom!(model, memLim, threads, careful)

    compStateSpace, compStateActionSpace, vbToInt, n = constructCompSpaces(M, speak)
    
    if goalTime < time()
        return "TimeOut", [], []
    end

    #define state-action frequency variables 
    @variable(model, f[1:n] >= 0, start = 0.0)

    #obtain q values and reverse neighbourhood
    qMat, revHood = qComp(compDesign, compStateSpace, compStateActionSpace, vbToInt; goalTime = goalTime)

    if speak
        println("q loaded")
        print(length(keys(qMat)))
        println(" values")
    end 

    if goalTime < time()
        return "TimeOut", [], []
    end

    #obtain cost matrix
    cMat = Dict()
    for vb in compStateActionSpace
        cMat[vbToInt[vb]] = compCostRate(vb[1],vb[2], compDesign)
    end

    if goalTime < time()
        return "TimeOut", [], []
    end

    #add all constraints
    for vPrime in compStateSpace 
        @constraint(model, sum(qMat[vbInt,vPrime]*f[vbInt] for vbInt in revHood[vPrime]) == 0)
        if goalTime < time()
            return "TimeOut", [], []
        end
    end

    @constraint(model, sum(f[i] for i in 1:n) == 1)

    #MOA optimiser
    @expression(model, cost_expr, sum(cMat[vbInt][1]*f[vbInt] for vbInt in 1:n))
    @expression(model, rel_expr, sum(cMat[vbInt][2]*f[vbInt] for vbInt in 1:n))
    @objective(model,
    Min,
    [cost_expr,rel_expr])

    optimize!(model)

    numSol = result_count(model)
    opCosts = [value(cost_expr, result = i) for i in 1:numSol]
    rels = [log(value(rel_expr, result = i)) for i in 1:numSol]
    policies = [compPolicyFromFreqs(value.(f, result = i), compStateActionSpace, vbToInt) for i in 1:numSol]

    if forceCoherence
        opCostsSeq = []
        relsSeq = []
        policiesSeq = []

        for i in 1:numSol
            opCost = opCosts[i]
            rel = rels[i]
            policy = policies[i]
            policySeq = compPolicySequencer(policy)
            
            if policy != policySeq
                opCost, rel = compMdpPELP(vbToInt, qMat, revHood, cMat, policySeq)
                policy = policySeq
            end

            if policiesSeq == [] || last(policies)!=policySeq
                push!(opCostsSeq, opCost)
                push!(relsSeq, rel)
                push!(policiesSeq, policySeq)
            end
        end
        return "Success", opCostsSeq, relsSeq, policiesSeq
    end

    return "Success", opCosts, rels, policies
end

function compMdpPELP(vbToInt, qMat, revHood, cMat, policy; careful = true, memLim = 12, threads = 4)
    model = direct_model(Gurobi.Optimizer(GRB_ENV))
    setOptimiserAttributesCustom!(model, memLim, threads, careful)

    #construct state-action space and integer equivalent
    compStateSpace = collect(keys(policy))
    reducedCompStateActionSpace = [[v,policy[v]] for v in compStateSpace]
    validInts = [vbToInt[vb] for vb in reducedCompStateActionSpace]

    #construct reduced reverse neighbourhood
    reducedRevHood = Dict()
    for vPrime in compStateSpace
        reducedRevHood[vPrime] = []
        for vbInt in validInts
            if vbInt in revHood[vPrime]
                push!(reducedRevHood[vPrime],vbInt)
            end
        end
    end

    #variables
    @variable(model, f[validInts] >= 0, start = 0.0)

    #constraints
    for vPrime in compStateSpace[1:(length(compStateSpace) - 1)]
        feasCompStateActionSpace = reducedRevHood[vPrime]
        @constraint(model, sum(qMat[vbInt,vPrime]*f[vbInt] for vbInt in feasCompStateActionSpace) == 0)
    end

    @constraint(model, sum(f[vbInt] for vbInt in validInts) == 1)
    @expression(model, cost_expr, sum(cMat[vbInt][1]*f[vbInt] for vbInt in validInts))
    @expression(model, rel_expr, sum(cMat[vbInt][2]*f[vbInt] for vbInt in validInts))
    #objective
    # @objective(model,
    # Min,
    # sum((cMat[sa][1] + p*cMat[sa][2])*f[sa] for sa in subStateActionSpace))
    
    optimize!(model)  
    opCost = value(cost_expr)
    lfr = log(value(rel_expr))
    
    return opCost, lfr
end

#########################################################
#Whole System Functions                                 #
#########################################################
"Returns the knapsack values of a state"
function stateKnapsackValue(s, probParams::ProblemParamsPostM)
    (; componentSet, knapsackBudgets, M) = probParams
    I = length(s)
    J = [length(M[i]) for i in 1:I]
    L = length(knapsackBudgets)
    knapsackValues = [[componentSet[i][j].knapsack for j in 1:J[i]] for i in 1:I] 
    compStateKnapsackValues = [compStateKnapsackValue(s[i],M[i], knapsackValues[i]) for i in 1:I]
    return [sum(compStateKnapsackValues[i][l] for i in 1:I) for l in 1:L]
end


"Given problem parameters (of type ProblemParamsPostM), produce all non-knapsack violating 
states"
function enumerateStatesConstrained(probParams::ProblemParamsPostM; speak = false)
    (; componentSet, knapsackBudgets, M) = probParams
    I = length(componentSet)
    J = [length(componentSet[i]) for i in 1:I]
    L = length(knapsackBudgets)
    knapsackValues = [[componentSet[i][j].knapsack for j in 1:J[i]] for i in 1:I]
    compStateSpaces = [enumerateCompStatesConstrained(M[i],i,knapsackValues,knapsackBudgets) for i in 1:I]
    InfList = [Inf for l in eachindex(knapsackBudgets)]

    if I == 1
        return [[s] for s in compStateSpaces[1]]
    end

    #Ensure that the generated states leave an estimate of enough room for the subsequent subsystems
    partialStates = [[s1,s2] for s1 in compStateSpaces[1] for s2 in compStateSpaces[2] if knapsackBudgets == Inf || knapsackBudgets == InfList || prod(stateKnapsackValue([s1,s2], probParams) .<= knapsackBudgets .- [sum(minimum([knapsackValues[iPrime][j][l] for j in 1:J[iPrime]]) for iPrime in 3:I; init = 0) for l in 1:L])]

    if speak
        for i in 3:I
            print(i)
            println(" Subsystems")
            partialStates = @showprogress [[sPartial;[sNew]] for sPartial in partialStates for sNew in compStateSpaces[i] if knapsackBudgets == Inf || knapsackBudgets == InfList || prod(stateKnapsackValue([sPartial;[sNew]], probParams) .<= knapsackBudgets .- [sum(minimum([knapsackValues[iPrime][j][l] for j in 1:J[iPrime]]) for iPrime in (i+1):I; init = 0) for l in 1:L])]
        end
    else
        for i in 3:I
            partialStates = [[sPartial;[sNew]] for sPartial in partialStates for sNew in compStateSpaces[i] if knapsackBudgets == Inf || knapsackBudgets == InfList || prod(stateKnapsackValue([sPartial;[sNew]], probParams) .<= knapsackBudgets .- [sum(minimum([knapsackValues[iPrime][j][l] for j in 1:J[iPrime]]) for iPrime in (i+1):I; init = 0) for l in 1:L])]
        end
    end

    if speak
        print(length(partialStates))
        print(" states.")
    end

    return partialStates
end 

function padPartialAction(a, I, J)
    Ia = length(a)
    return [a;[[0 for j in 1:J[i]] for i in (Ia + 1):I]]
end 

function enumerateFeasibleActionsConstrained(s, probParams::ProblemParamsPostM)
    (; componentSet, knapsackBudgets, M) = probParams
    I = length(componentSet)
    J = [length(componentSet[i]) for i in 1:I]
    L = length(knapsackBudgets)
    knapsackValues = [[componentSet[i][j].knapsack for j in 1:J[i]] for i in 1:I]

    compActionSpaces = [enumerateFeasibleCompActionsConstrained(s[i], i, M[i], knapsackValues, knapsackBudgets) for i in 1:I]

    InfList = [Inf for l in eachindex(knapsackBudgets)]

    if I == 1
        return [[a] for a in compActionSpaces[1]]
    end

    partialActions = [[a1,a2] for a1 in compActionSpaces[1] for a2 in compActionSpaces[2] if knapsackBudgets == Inf || knapsackBudgets == InfList || prod(stateKnapsackValue(postActionState(s,padPartialAction([a1,a2],I,J)), probParams) .<= knapsackBudgets)]
    for i in 3:I
        partialActions = [[a1;[a2]] for a1 in partialActions for a2 in compActionSpaces[i] if knapsackBudgets == Inf || knapsackBudgets == InfList || prod(stateKnapsackValue(postActionState(s,padPartialAction([a1;[a2]],I,J)), probParams) .<= knapsackBudgets)]
    end
    return partialActions
end

function enumerateStateActionsConstrained(probParams; speak = false)
    stateSpace = enumerateStatesConstrained(probParams; speak = speak)
    return enumerateStateActionsConstrained(probParams, stateSpace; speak = speak)
end

function enumerateStateActionsConstrained(probParams::ProblemParamsPostM, stateSpace; speak = false)
    stateActionSpace = []
    saToInt = Dict()
    n = 0

    if speak
        @showprogress for s in stateSpace
            actionSpace = enumerateFeasibleActionsConstrained(s, probParams)
            stateActionSpace = [stateActionSpace; [[s,a] for a in actionSpace]]
        end 
    else
        for s in stateSpace
            actionSpace = enumerateFeasibleActionsConstrained(s, probParams)
            stateActionSpace = [stateActionSpace; [[s,a] for a in actionSpace]]
        end 
    end 

    for sa in stateActionSpace
        n = n + 1
        saToInt[sa] = n
    end
    
    if speak
        print(n)
        println(" state-action pairs.")
    end

    return stateActionSpace, saToInt
end

"Returns post-action state"
function postActionState(s,a)
    I = length(s)
    J = [length(s[i]) for i in 1:I]
    sPrime = deepcopy(s)
    for i in 1:I
        for j in 1:J[i]
            sPrime[i][j] = sPrime[i][j] .+ (a[i][j] .* [1,-1])
        end
    end
    return sPrime
end

"Given a state s and problem parameters equipped with max copies M, returns the bi-objective cost rate
of the state s under the 0 action"
function costRate(s, probParams::ProblemParamsPostM)
    (; M, componentSet) = probParams
    I = length(s)

    #find compartment costs
    compCostRates = [compCostRate(s[i], CompartmentDesign(componentSet[i],M[i])) for i in 1:I] 

    #return sum of costs and logical-or of failure indicators 
    return [sum(compCostRates[i][1] for i in 1:I), 1 - prod((1 - compCostRates[i][2]) for i in 1:I)] 
end

"Given a state s, action a, and problem parameters equipped with max copies M, returns the bi-objective 
cost rate of the pair (s,a)"
function costRate(s,a, probParams::ProblemParamsPostM)
    return costRate(postActionState(s,a), probParams)
end

function stateActionSpaceSize(probParams::ProblemParamsPostM)
    return stateActionSpaceSize(probParams.M)
end

function stateActionSpaceSize(M)
    I = length(M)
    J = [length(M[i]) for i in 1:I]
    return prod(((M[i][j] + 1)/6) * (M[i][j]^2 + 5M[i][j] + 6) for i in 1:I for j in 1:J[i])
end

"Returns the full-system q matrix and reverse neighbours"
function q(probParams::ProblemParamsPostM, stateSpace, stateActionSpace, saToInt; goalTime = Inf, speak = false)
    if time()>goalTime
        return Dict()
    end

    (; componentSet, knapsackBudgets, M) = probParams 
    I = length(M)
    J = [length(M[i]) for i in 1:I]
    q = Dict()
    revHood = Dict([(v,[]) for v in stateSpace])
    
    #Progress Bar
    p = Progress(length(stateActionSpace); enabled = speak)

    if speak
        println("Constructing q")
    end

    for sa in stateActionSpace
        s = sa[1]
        a = sa[2]
        saInt = saToInt[sa]
        sPost = postActionState(s,a)
        total = 0.0

        for i in 1:I
            for j in 1:J[i]
                sRepSucc = deepcopy(sPost)
                sRepSucc[i][j] .+= [-1,0]
                # sRepFail = deepcopy(sPost)
                # sRepFail[i][j] .+= [-1,1]
                sDeg = deepcopy(sPost)
                sDeg[i][j] .+= [0,1]
                
                tau = componentSet[i][j].tau 
                alpha = componentSet[i][j].alpha 
                numRep = sPost[i][j][1]

                if numRep > 0
                    q[saInt, sRepSucc] = tau*numRep
                    total += tau*numRep
                    try
                        push!(revHood[sRepSucc], saInt)
                    catch error
                        if isa(error, KeyError)
                            revHood[sRepSucc] = [saInt]
                        else
                            throw(error)
                        end
                    end 

                    # if sRepFail != s 
                    #     q[saInt, sRepFail] = alpha*numRep
                    #     total += alpha*numRep
                    #     push!(revHood[sRepFail], saInt)
                    # end
                end
                
                numHealthy = M[i][j] - sum(s[i][j])
                if numHealthy > 0
                    q[saInt, sDeg] = numHealthy*alpha
                    total += numHealthy*alpha
                    try
                        push!(revHood[sDeg], saInt)
                    catch error
                        if isa(error, KeyError)
                            revHood[sDeg] = [saInt]
                        else
                            throw(error)
                        end
                    end
                end
            end
        end 

        q[saInt, s] = -total 
        push!(revHood[s], saInt)

        timeLeft = goalTime - time()
        if timeLeft < 0
            return Dict(), Dict()
        end

        next!(p)
    end
    
    if speak
        print(length(q))
        println(" q values.")
    end

    return q, revHood
end 

function policyFromFreqs(f, stateActionSpace, saToInt)
    policy = Dict()
    for sa in stateActionSpace
        if f[saToInt[sa]] > 0
            policy[sa[1]] = sa[2]
        end
    end

    return policy
end

function constructSpaces(probParams; speak = false)
    if speak
        println("Constructing State Space")
    end
    stateSpace = enumerateStatesConstrained(probParams; speak = speak)

    if speak
        println("Constructing State-Action Space")
    end
    stateActionSpace, saToInt = enumerateStateActionsConstrained(probParams, stateSpace; speak = speak)
    n = length(stateActionSpace)

    return stateSpace, stateActionSpace, saToInt, n
end

function mdpDesignMILP_MOA(probParams::ProblemParamsPostM; speak = false, careful = true, timeLimit = Inf, memLim = 12, threads = 4, moaAlg = MOA.Dichotomy, solutionLimit = Inf, gurobiMethod = -1, concurrentMethod = -1, nodeMethod = -1, coverCuts = -1, cuts = -1, noRelHeur = false, MIPGap = 1e-4)
    startTime = time()
    goalTime = Inf
    if timeLimit < Inf 
        goalTime = time() + timeLimit 
    end

    #Unwrap problem parameters
    (; componentSet, knapsackBudgets, M) = probParams 
    I = length(M)
    J = [length(M[i]) for i in 1:I]
    L = length(knapsackBudgets)

    #Solver boilerplate
    model = JuMP.Model(() -> MOA.Optimizer(Gurobi.Optimizer))
    set_attribute(model, MOA.Algorithm(), moaAlg())
    if solutionLimit < Inf
        set_attribute(model, MOA.SolutionLimit(), solutionLimit)
    end

    setOptimiserAttributesCustom!(model, memLim, threads, careful; output = speak, method = gurobiMethod, concurrentMethod = concurrentMethod, nodeMethod = nodeMethod, coverCuts = coverCuts, cuts = cuts)
    set_optimizer_attribute(model, "MIPGap", MIPGap)
    #Construct spaces
    stateSpace, stateActionSpace, saToInt, n = constructSpaces(probParams; speak = speak)

    if goalTime < time()
        return "TimeOut", [], [], []
    end

    #Add state-action freq and design variables
    @variable(model, f[1:n] >= 0, start = 0.0)
    @variable(model, x[i=1:I, j=1:J[i], k=1:M[i][j]] >=0, Bin)

    #Construct q and reverse neighbourhood dictionaries
    qMat, revHood = q(probParams, stateSpace, stateActionSpace, saToInt; goalTime = goalTime, speak = speak)
    if goalTime < time()
        return "TimeOut", [], [], []
    end

    #Construct cost matrix
    cMat = Dict()
    if speak
        println("Constructing Cost Matrix")
        cMat = Dict(@showprogress [(saToInt[sa], costRate(sa[1],sa[2],probParams)) for sa in stateActionSpace])
    else
        cMat = Dict([(saToInt[sa], costRate(sa[1],sa[2],probParams)) for sa in stateActionSpace])
    end

    if goalTime < time()
        return "TimeOut", [], [], []
    end

    #Constraints 
    if speak
        println("Constructing Constraints")
    end

    #MDP-only Constraints
    p = Progress(length(stateSpace); enabled = speak)
    for sPrime in stateSpace
        @constraint(model, sum(qMat[saInt, sPrime]*f[saInt] for saInt in revHood[sPrime]) == 0)
        next!(p)
    end

    @constraint(model, sum(f[i] for i in 1:n) == 1)

    #Design-only Constraints
    #Knapsack 
    for l in 1:L
        @constraint(model, sum(componentSet[i][j].knapsack[l]*x[i,j,k] for i in 1:I for j in 1:J[i] for k in 1:M[i][j]) <= knapsackBudgets[l])
    end
    #At least one per subsystem
    for i in 1:I
        @constraint(model, sum(x[i,j,k] for j in 1:J[i] for k in 1:M[i][j]) >= 1)
    end

    #Linking constraints
    @constraint(model, [i=1:I, j=1:J[i], k=1:M[i][j]], sum(f[saToInt[sa]] for sa in stateActionSpace if M[i][j] - postActionState(sa[1],sa[2])[i][j][2] >= k) <= x[i,j,k])

    if goalTime < time()
        return "TimeOut", [], [], []
    end

    #Optimise 
    @expression(model, cost_expr, sum(cMat[saInt][1]*f[saInt] for saInt in 1:n))
    @expression(model, rel_expr, sum(cMat[saInt][2]*f[saInt] for saInt in 1:n))

    #Valid inequalities to help(?) the solver
    @constraint(model, cost_expr >= 0)
    @constraint(model, rel_expr >= 0)
    @constraint(model, rel_expr <= 1)

    @objective(model,
    Min,
    [cost_expr,rel_expr])

    timeLeft = goalTime - time()
    if timeLeft > 0
        set_attribute(model, MOI.TimeLimitSec(), timeLeft)
        set_optimizer_attribute(model, "TimeLimit", timeLeft)
    else
        return "TimeOut", [], [], []
    end

    if speak
        println("Model Construction Complete. Now Optimising...")
    end 
    empty!(qMat)
    empty!(revHood)
    empty!(cMat)
    GC.gc()

    buildTime = time() - startTime 
    if noRelHeur
        set_optimizer_attribute(model, "NoRelHeurTime", buildTime)
    end
    optimize!(model)

    numSol = result_count(model)
    opCosts = [value(cost_expr, result = i) for i in 1:numSol]
    rels = [log(value(rel_expr, result = i)) for i in 1:numSol]
    designs = [value.(x, result = i) for i in 1:numSol]
    policies = [policyFromFreqs(value.(f, result = i), stateActionSpace, saToInt) for i in 1:numSol]

    return "Success", opCosts, rels, designs, policies
end

function mdpDesignMILP_relOnly(probParams::ProblemParamsPostM; speak = false, careful = true, timeLimit = Inf, memLim = 12, threads = 4, gurobiMethod = -1, concurrentMethod = -1, nodeMethod = -1, coverCuts = -1, cuts = -1, noRelHeur = false)
    startTime = time()
    goalTime = Inf
    if timeLimit < Inf 
        goalTime = time() + timeLimit 
    end

    #Unwrap problem parameters
    (; componentSet, knapsackBudgets, M) = probParams 
    I = length(M)
    J = [length(M[i]) for i in 1:I]
    L = length(knapsackBudgets)

    #Solver boilerplate
    model = direct_model(Gurobi.Optimizer())

    setOptimiserAttributesCustom!(model, memLim, threads, careful; output = speak, method = gurobiMethod, concurrentMethod = concurrentMethod, nodeMethod = nodeMethod, coverCuts = coverCuts, cuts = cuts)

    #Construct spaces
    stateSpace, stateActionSpace, saToInt, n = constructSpaces(probParams; speak = speak)

    if goalTime < time()
        return "TimeOut", [], [], []
    end

    #Add state-action freq and design variables
    @variable(model, f[1:n] >= 0, start = 0.0)
    @variable(model, x[i=1:I, j=1:J[i], k=1:M[i][j]] >=0, Bin)

    #Construct q and reverse neighbourhood dictionaries
    qMat, revHood = q(probParams, stateSpace, stateActionSpace, saToInt; goalTime = goalTime, speak = speak)
    if goalTime < time()
        return "TimeOut", [], [], []
    end

    #Construct cost matrix
    cMat = Dict()
    if speak
        println("Constructing Cost Matrix")
        cMat = Dict(@showprogress [(saToInt[sa], costRate(sa[1],sa[2],probParams)) for sa in stateActionSpace])
    else
        cMat = Dict([(saToInt[sa], costRate(sa[1],sa[2],probParams)) for sa in stateActionSpace])
    end

    if goalTime < time()
        return "TimeOut", [], [], []
    end

    #Constraints 
    if speak
        println("Constructing Constraints")
    end

    #MDP-only Constraints
    p = Progress(length(stateSpace); enabled = speak)
    for sPrime in stateSpace
        @constraint(model, sum(qMat[saInt, sPrime]*f[saInt] for saInt in revHood[sPrime]) == 0)
        next!(p)
    end

    @constraint(model, sum(f[i] for i in 1:n) == 1)

    #Design-only Constraints
    #Knapsack 
    for l in 1:L
        @constraint(model, sum(componentSet[i][j].knapsack[l]*x[i,j,k] for i in 1:I for j in 1:J[i] for k in 1:M[i][j]) <= knapsackBudgets[l])
    end
    #At least one per subsystem
    for i in 1:I
        @constraint(model, sum(x[i,j,k] for j in 1:J[i] for k in 1:M[i][j]) >= 1)
    end

    #Linking constraints
    @constraint(model, [i=1:I, j=1:J[i], k=1:M[i][j]], sum(f[saToInt[sa]] for sa in stateActionSpace if M[i][j] - postActionState(sa[1],sa[2])[i][j][2] >= k) <= x[i,j,k])

    if goalTime < time()
        return "TimeOut", [], [], []
    end

    #Optimise 
    @expression(model, cost_expr, sum(cMat[saInt][1]*f[saInt] for saInt in 1:n))
    @expression(model, rel_expr, sum(cMat[saInt][2]*f[saInt] for saInt in 1:n))

    #Valid inequalities to help(?) the solver
    @constraint(model, cost_expr >= 0)
    @constraint(model, rel_expr >= 0)
    @constraint(model, rel_expr <= 1)

    @objective(model,
    Min,
    rel_expr)

    timeLeft = goalTime - time()
    if timeLeft > 0
        set_optimizer_attribute(model, "TimeLimit", timeLeft)
    else
        return "TimeOut", [], [], []
    end

    if speak
        println("Model Construction Complete. Now Optimising...")
    end 
    empty!(qMat)
    empty!(revHood)
    empty!(cMat)
    GC.gc()

    buildTime = time() - startTime 
    if noRelHeur
        set_optimizer_attribute(model, "NoRelHeurTime", buildTime)
    end 
    optimize!(model)

    opCost = value(cost_expr)
    rel = log(value(rel_expr)) 
    design = value.(x)
    policy = policyFromFreqs(value.(f), stateActionSpace, saToInt) 

    return "Success", opCost, rel, design, policy
end

function mdpLP_MOA(sysDesign::SystemDesign; speak = false, careful = true, timeLimit = Inf, memLim = 12, threads = 4, moaAlg = MOA.Dichotomy, solutionLimit = Inf, gurobiMethod = -1, concurrentMethod = -1, nodeMethod = -1, coverCuts = -1, cuts = -1, noRelHeur = false, MIPGap = 1e-4)
    startTime = time()
    goalTime = Inf
    if timeLimit < Inf 
        goalTime = time() + timeLimit 
    end

    #Unwrap problem parameters
    (; componentSet, M) = sysDesign
    knapsackBudgets = [Inf for l in eachindex(componentSet[1][1].knapsack)] 
    probParams = ProblemParamsPostM(componentSet, knapsackBudgets, M)

    I = length(M)
    J = [length(M[i]) for i in 1:I]
    L = length(knapsackBudgets)

    #Solver boilerplate
    model = JuMP.Model(() -> MOA.Optimizer(Gurobi.Optimizer))
    set_attribute(model, MOA.Algorithm(), moaAlg())
    if solutionLimit < Inf
        set_attribute(model, MOA.SolutionLimit(), solutionLimit)
    end

    setOptimiserAttributesCustom!(model, memLim, threads, careful; output = speak, method = gurobiMethod, concurrentMethod = concurrentMethod, nodeMethod = nodeMethod, coverCuts = coverCuts, cuts = cuts)
    set_optimizer_attribute(model, "MIPGap", MIPGap)
    
    #Construct spaces
    stateSpace, stateActionSpace, saToInt, n = constructSpaces(probParams; speak = speak)

    if goalTime < time()
        return "TimeOut", [], [], []
    end

    #Add state-action freq and design variables
    @variable(model, f[1:n] >= 0, start = 0.0)

    #Construct q and reverse neighbourhood dictionaries
    qMat, revHood = q(probParams, stateSpace, stateActionSpace, saToInt; goalTime = goalTime, speak = speak)
    if goalTime < time()
        return "TimeOut", [], [], []
    end

    #Construct cost matrix
    cMat = Dict()
    if speak
        println("Constructing Cost Matrix")
        cMat = Dict(@showprogress [(saToInt[sa], costRate(sa[1],sa[2],probParams)) for sa in stateActionSpace])
    else
        cMat = Dict([(saToInt[sa], costRate(sa[1],sa[2],probParams)) for sa in stateActionSpace])
    end

    if goalTime < time()
        return "TimeOut", [], [], []
    end

    #Constraints 
    if speak
        println("Constructing Constraints")
    end

    #MDP-only Constraints
    p = Progress(length(stateSpace); enabled = speak)
    for sPrime in stateSpace
        @constraint(model, sum(qMat[saInt, sPrime]*f[saInt] for saInt in revHood[sPrime]) == 0)
        next!(p)
    end

    @constraint(model, sum(f[i] for i in 1:n) == 1)

    if goalTime < time()
        return "TimeOut", [], [], []
    end

    #Optimise 
    @expression(model, cost_expr, sum(cMat[saInt][1]*f[saInt] for saInt in 1:n))
    @expression(model, rel_expr, sum(cMat[saInt][2]*f[saInt] for saInt in 1:n))

    #Valid inequalities to help(?) the solver
    @constraint(model, cost_expr >= 0)
    @constraint(model, rel_expr >= 0)
    @constraint(model, rel_expr <= 1)

    @objective(model,
    Min,
    [cost_expr,rel_expr])

    timeLeft = goalTime - time()
    if timeLeft > 0
        set_attribute(model, MOI.TimeLimitSec(), timeLeft)
        set_optimizer_attribute(model, "TimeLimit", timeLeft)
    else
        return "TimeOut", [], [], []
    end

    if speak
        println("Model Construction Complete. Now Optimising...")
    end 
    empty!(qMat)
    empty!(revHood)
    empty!(cMat)
    GC.gc()

    buildTime = time() - startTime 
    if noRelHeur
        set_optimizer_attribute(model, "NoRelHeurTime", buildTime)
    end
    optimize!(model)

    numSol = result_count(model)
    opCosts = [value(cost_expr, result = i) for i in 1:numSol]
    rels = [log(value(rel_expr, result = i)) for i in 1:numSol]
    policies = [policyFromFreqs(value.(f, result = i), stateActionSpace, saToInt) for i in 1:numSol]

    return "Success", opCosts, rels, policies
end

function subsystemLFRMinimiser(probParams::ProblemParamsPostM; memLim = 12, threads = 4, careful = true)
    (; componentSet, knapsackBudgets, M) = probParams
    L = length(knapsackBudgets)

    if length(componentSet) != 1
        throw(DomainError(componentSet, "This method is only valid for single subsystem problems"))
    end
    innerComponentSet = componentSet[1]
    J = length(innerComponentSet)

    taus = [c.tau for c in innerComponentSet]
    alphas = [c.alpha for c in innerComponentSet]
    qs = alphas ./ (alphas .+ taus)

    #Solver boilerplate
    model = direct_model(Gurobi.Optimizer())
    setOptimiserAttributesCustom!(model, memLim, threads, careful)

    @variable(model, x[1:J]>=0, Int)

    for l in 1:L
        @constraint(model, sum(innerComponentSet[j].knapsack[l]*x[j] for j in 1:J) <= knapsackBudgets[l])
    end

    @objective(model, 
    Min,
    sum(log(qs[j])*x[j] for j in 1:J))

    optimize!(model)

    return objective_value(model), value.(x)
end

function subsystemBODOP(probParams::ProblemParamsPostM; epsilonStep = -0.1, delta = 0.1, memLim = 12, threads = 4, careful = true)
    #Unwrap probParams
    (; componentSet, knapsackBudgets, M) = probParams
    L = length(knapsackBudgets)

    if length(componentSet) != 1
        throw(DomainError(componentSet, "This method is only valid for single subsystem problems"))
    end
    innerComponentSet = componentSet[1]
    J = length(innerComponentSet)

    taus = [c.tau for c in innerComponentSet]
    alphas = [c.alpha for c in innerComponentSet]
    qs = alphas ./ (alphas .+ taus)
    ps = 1 .- qs 

    rs = [c.r for c in innerComponentSet]
    cs = [c.c for c in innerComponentSet]

    perm = sortperm(cs)
    
    qsPerm = qs[perm]
    psPerm = ps[perm]
    rsPerm = rs[perm]
    csPerm = cs[perm]

    #Failure-Only Solve
    fdop = subsystemLFRMinimiser(probParams; memLim = memLim, threads = threads, careful = careful)

    #Solver boilerplate
    model = direct_model(Gurobi.Optimizer())
    setOptimiserAttributesCustom!(model, memLim, threads, careful)

    #Design and continuous variables
    @variable(model, x[j = 1:J, k = 1:M[1][j]]>=0, Bin)
    @variable(model, y[j = 1:J, k = 1:M[1][j]]>=0)
    @variable(model, z[j = 1:J, k = 1:M[1][j]]>=0)

    #Knapsack constraints
    for l in 1:L
        @constraint(model, sum(innerComponentSet[j].knapsack[l]*x[j,k] for j in 1:J for k in 1:M[1][j]) <= knapsackBudgets[l])
    end

    #Probability Chain constraints
    @constraints(model, begin
        y[1,1] + z[1,1] == 1
        [j = 1:J, k = 1:M[1][j]-1], y[j,k+1] + z[j,k+1] == z[j,k]
        [j = 2:J], y[j,1] + z[j,1] == z[j-1,M[1][j-1]]
        
        [j = 1:J, k=1:M[1][j]], y[j,k] <= psPerm[j]*x[j,k]

        [j = 1:J, k = 1:M[1][j]-1], y[j,k+1] <= psPerm[j]*z[j,k]
        [j = 2:J], y[j,1] <= psPerm[j]*z[j-1, M[1][j-1]]
    end)

    #Objective 
    costExpr = sum(rsPerm[j]*qsPerm[j]*x[j,k] + csPerm[j]y[j,k] for j in 1:J for k in 1:M[1][j])
    objExpr = costExpr + (1+delta)*csPerm[J]*z[J,M[1][J]]
    logRelExpr = sum(log(qsPerm[j])*x[j,k] for j in 1:J for k in 1:M[1][j])
    @objective(model, Min, objExpr)

    #epsilon-constraint optimisation
    opCosts = []
    rels = []
    designs = []

    epsilon = 0.0
    while epsilon > fdop[1]
        #update e-constraint
        @constraint(model, logRelExpr <= epsilon)

        #re-optimise
        optimize!(model)

        #add new solution to lists
        push!(opCosts, value.(costExpr))
        epsilon = value.(logRelExpr)
        push!(rels, epsilon) 
        xVal = value.(x)
        xInt = [sum(xVal[j,k] for k in 1:M[1][j]) for j in 1:J]
        xIntUnperm = Int.(xInt[invperm(perm)])
        #println(xIntUnperm)
        push!(designs, xIntUnperm)

        #update epsilon
        epsilon = epsilon + epsilonStep
    end

    #println(designs)
    if !(fdop[2] in designs)
        push!(designs, fdop[2])
    end

    return opCosts, rels, designs
end

function preSP2DesignFilter(designs)
    nonDomDesigns = []
    for d in designs 
        dominated = false
        for dPrime in designs
            diff = d - dPrime 
            if prod(diff .<= 0) && sum(diff) < 0
                dominated = true
                break
            end
        end

        if !dominated 
            push!(nonDomDesigns, d)
        end
    end
    #println(nonDomDesigns)
    return nonDomDesigns 
end

function subsystemSP2(probParams::ProblemParamsPostM, filteredDesigns)
    (; componentSet) = probParams
    opCosts = []
    rels = []
    policies = []
    designs = []

    for d in eachindex(filteredDesigns)
        design = filteredDesigns[d]
        sysDesign = SystemDesign(componentSet, [design])
        status, newOpCosts, newRels, newPolicies = mdpLP_MOA(sysDesign)
        designReps = fill(design, length(newOpCosts))

        append!(opCosts, newOpCosts)
        append!(rels, newRels)
        append!(policies, newPolicies)
        append!(designs, designReps)
    end

    nonDomOpCosts = []
    nonDomRels = []
    nonDomPolicies = []
    nonDomDesigns = []

    for sol in eachindex(opCosts)
        dominated = false
        for solPrime in eachindex(opCosts)
            if (opCosts[sol] >= opCosts[solPrime] && rels[sol] > rels[solPrime]) || (opCosts[sol] > opCosts[solPrime] && rels[sol] >= rels[solPrime])
                dominated = true
                break
            end
        end

        if dominated
            continue 
        end

        unique = true
        for solPrime in eachindex(nonDomOpCosts)
            if opCosts[sol] == nonDomOpCosts[solPrime] && rels[sol] == nonDomRels[solPrime]
                unique = false
                break
            end
        end

        if unique
            push!(nonDomOpCosts, opCosts[sol])
            push!(nonDomRels, rels[sol])
            push!(nonDomPolicies, policies[sol])
            push!(nonDomDesigns, designs[sol])
        end
    end

    return nonDomOpCosts, nonDomRels, nonDomPolicies, nonDomDesigns
end

function subsystemAPP(probParams::ProblemParamsPostM)
    sp1OpCosts, sp1Rels, designs = subsystemBODOP(probParams)
    filteredDesigns = preSP2DesignFilter(designs)
    return subsystemSP2(probParams, filteredDesigns)
end 

# comp = Component(1.0,100.0,0.01,1.0, [1])
# I = 1
# J = 1
# comp = Component(1.0, 100.0, 0.01, 1.0, [1])
# thisComponentSet = [[comp for j in 1:J] for i in 1:I]
# probParamsPre = ProblemParamsPreM(thisComponentSet,[5]) #[I*J])
# probParams = ProblemParamsPostM(probParamsPre)
# stateActionSpaceSize(probParams)

# test = mdpDesignMILP_MOA(probParams; speak = true)
# status, opCosts, rels, designs, policies = test
# StatsPlots.plot(test[2],test[3], seriestype=:scatter)
# p = 0.99

# rel4 = 4log(1-p)
# opCost4 = 1 - exp(rel4) + 4*(1-p)*100.0
# @time S = enumerateStatesConstrained(probParams; speak= true)
# s = S[2]
# A = enumerateFeasibleActionsConstrained(s, probParams)
# @time SA = enumerateStateActionsConstrained(probParams; speak = true)


#StatsPlots.plot!([opCost4],[rel4], seriestype=:scatter)
