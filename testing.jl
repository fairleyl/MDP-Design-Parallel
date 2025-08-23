println("Start")
ENV["GUROBI_HOME"] = "/home/fairleyl/gurobi1103/linux64" #edit to point to your own gurobi installation
ENV["GRB_LICENSE_FILE"]="/home/fairleyl/gurobi1103/gurobi.lic" #and licence
ENV["GUROBI_JL_USE_GUROBI_JLL"] = "false"
using Gurobi
const GRB_ENV = Gurobi.Env()
include("functions.jl")

#14 Subsystem Data
taus = [fill(1.0,4),
        fill(1.0,3),
        fill(1.0,4),
        fill(1.0,3),
        fill(1.0,3),
        fill(1.0,4),
        fill(1.0,3),
        fill(1.0,3),
        fill(1.0,4),
        fill(1.0,3),
        fill(1.0,3),
        fill(1.0,4),
        fill(1.0,3),
        fill(1.0,4)]

cs = deepcopy(taus)

rs = [fill(100.0,4),
    fill(100.0,3),
    fill(100.0,4),
    fill(100.0,3),
    fill(100.0,3),
    fill(100.0,4),
    fill(100.0,3),
    fill(100.0,3),
    fill(100.0,4),
    fill(100.0,3),
    fill(100.0,3),
    fill(100.0,4),
    fill(100.0,3),
    fill(100.0,4)]

ps = [[0.9,0.93,0.91,0.95],
    [0.95,0.94,0.93],
    [0.85,0.9,0.87,0.92],
    [0.93,0.87,0.85],
    [0.94,0.93,0.95],
    [0.99,0.98,0.97,0.96],
    [0.91,0.92,0.94],
    [0.81,0.90,0.91],
    [0.97,0.99,0.96,0.91],
    [0.83,0.85,0.9],
    [0.94,0.95,0.96],
    [0.79,0.82,0.85,0.9],
    [0.98,0.99,0.97],
    [0.9,0.92,0.95,0.99]]
alphas = [1.0 ./ ps[i] .- 1.0 for i in 1:14]
Cs = [[1,1,2,2],
    [2,1,1],
    [2,3,1,4],
    [3,4,5],
    [2,2,3],
    [3,3,2,2],
    [4,4,5],
    [3,5,6],
    [2,3,4,3],
    [4,4,5],
    [3,4,5],
    [2,3,4,5],
    [2,3,2],
    [4,4,5,6]]
ws = [[3,4,2,5],
    [8,10,9],
    [7,5,6,4],
    [5,6,4],
    [4,3,5],
    [5,4,5,4],
    [7,8,9],
    [4,7,6],
    [8,9,7,8],
    [6,5,6],
    [5,6,6],
    [4,5,6,7],
    [5,5,6],
    [6,7,6,9]
]


#Due to Julia's JIT compiler, run this small problem instance first to "warm up" the functions
I = length(ws)
J = [length(ws[i]) for i in 1:I]
knapsacks = [[[Cs[i][j],ws[i][j]] for j in 1:J[i]] for i in 1:I]

masterComponentSet = componentSet(cs, rs, alphas, taus, knapsacks)
toy = [masterComponentSet[1]]
knapsackBudgets = [6,6]
probParamsPre = ProblemParamsPreM(toy,knapsackBudgets) #[I*J])
probParams = ProblemParamsPostM(probParamsPre)
stateActionSpaceSize(probParams)
GC.gc()

@time exactTest = mdpDesignMILP_MOA(probParams; speak = true, careful = true, gurobiMethod = 4, concurrentMethod = 0, nodeMethod = 2, coverCuts = -1, noRelHeur = false, solutionLimit = Inf, timeLimit = Inf)
@time heurTest = subsystemAPP(probParams)
exactTest[3]
heurTest[4]

exactOpCosts = exactTest[2]
exactRels = exactTest[3]

heurOpCosts = heurTest[1]
heurRels = heurTest[2]

StatsPlots.plot(exactOpCosts, exactRels, seriestype=:scatter, label = "Exact")
StatsPlots.plot!(heurOpCosts, heurRels, seriestype=:scatter, label = "APP")

#Big Experiment - MILP vs APP

filename = "Documents/Paper1BigExp_14-08-2025.dat" 
progressFilename = "Documents/Paper1BigExp_14-08-2025_progress.txt"
progress = ""

outDict = deserialize(filename)

using Dates
for i in 1:14
    wMin = minimum(ws[i])
    compSet = [masterComponentSet[i]]

    for mult in 3:8
        budget = mult*wMin 
        budgets = [budget,budget]

        print("Instance: ")
        println((i,budget))

        probParamsPre = ProblemParamsPreM(compSet,budgets) 
        probParams = ProblemParamsPostM(probParamsPre)
        startTimeExact = time()
        exact = mdpDesignMILP_MOA(probParams; speak = true, careful = true, gurobiMethod = 4, concurrentMethod = 0, nodeMethod = 2, cuts = 3, noRelHeur = false, solutionLimit = Inf, timeLimit = 3600)
        endTimeExact = time()
        GC.gc()

        startTimeHeur = time()
        heur = subsystemAPP(probParams)
        endTimeHeur = time()

	startTimeDop = time()
	dop = subsystemBODOP(probParams)
	endTimeDop = time()
	
        outDict[(i,budget)] = [[exact, endTimeExact - startTimeExact],[heur, endTimeHeur-startTimeHeur],[dop, endTimeDop-startTimeDop]]
        progress = progress * string((i,budget)) * " " * string(now()) * "\n"
        open(progressFilename,"w") do file
            write(file, progress)
        end

        serialize(filename, outDict)
    end
end

#Find solutions missed by APP, outside of given tolerence
TOL = 0.02
for i in 1:14
    wMin = minimum(ws[i])
    compSet = [masterComponentSet[i]]

    for mult in 3:8
        budget = mult*wMin 
        budgets = [budget,budget]

        print("Instance: ")
        println((i,budget))

        exact = outDict[(i,budget)][1][1]
        heur = outDict[(i,budget)][2][1]
        
        #find missed solutions
        missedSolutions = []
        for index in eachindex(exact[2])
            found = false
            exactOpCost = exact[2][index]
            exactRel = exact[3][index]
            exactDesign = exact[4][index]

            if exactOpCost == 0.0
                continue
            end

            for heurIndex in eachindex(heur[1])
                heurOpCost = heur[1][heurIndex]
                heurRel = heur[2][heurIndex]

                if heurOpCost == 0.0
                    continue
                end

                if abs((exactOpCost - heurOpCost)/exactOpCost) <= TOL && abs((exactRel - heurRel)/exactRel) <= TOL
                    found = true
                    break
                end
            end

            if !found
                push!(missedSolutions, [exactOpCost, exactRel, exactDesign])
            end
        end

        #check for domination
        domination = Dict([(heurIndex,[]) for heurIndex in eachindex(heur[1])])
        for heurIndex in eachindex(heur[1])
            heurOpCost = heur[1][heurIndex]
            heurRel = heur[2][heurIndex]

            for missedSol in missedSolutions
                exactOpCost = missedSol[1]
                exactRel = missedSol[2]
                if (exactOpCost < heurOpCost && exactRel <= heurRel) || (exactOpCost <= heurOpCost && exactRel < heurRel)
                    push!(domination[heurIndex], missedSol)
                end
            end
        end
        
        domSols = sum(v != [] for v in values(domination))
        push!(outDict[(i,budget)],[missedSolutions, domination, domSols])
    end
end

#Find instances with any domination
for i in 1:14
    wMin = minimum(ws[i])
    compSet = [masterComponentSet[i]]

    for mult in 3:8
        budget = mult*wMin 
        if outDict[(i,budget)][4][3] > 0
            println((i,budget))
        end
    end
end

# (5, 12)
# (5, 24)

#Find instances with any missing solutions

numMissing = 0
for i in 1:14
    wMin = minimum(ws[i])
    compSet = [masterComponentSet[i]]

    for mult in 3:8
        budget = mult*wMin 
        if length(outDict[(i,budget)][4][1]) > 0
            println((i,budget))
            numMissing += 1
        end
    end
end

# (5, 12) #major, with domination
# (5, 24) #easily spotted but minor, and two instances of domination
# (6, 24) #easily spotted but minor
# (8, 20) #
# (9, 49) #one missed, but dominated but an APP solution. Due to numerical error (LFR around -23)
# (10, 20) #easily spotted but minor
# (12, 24) #negligible 
# (13, 25) #easily spotted but minor
# (13, 30) #One easily spotted. For the other, APP fails to produce maximum reliability solution
# (13, 35) #Exact produces point dominated by itself due to numerical error
# (13, 40) #Similar to above 
# (14, 36) #
# (14, 48) #one missed, but dominated but an APP solution. Due to numerical error (LFR around -23)

#Find domination of APP vs DOP

for i in 1:14
    wMin = minimum(ws[i])
    compSet = [masterComponentSet[i]]

    for mult in 3:8
        budget = mult*wMin 
        budgets = [budget,budget]

        print("Instance: ")
        print((i,budget))
        print(": ")
        heur = outDict[(i,budget)][2][1]
        dop = outDict[(i,budget)][3][1]
        
        #check for domination
        dominated = 0

        for dopIndex in eachindex(dop[1])
            dopOpCost = dop[1][dopIndex]
            dopRel = dop[2][dopIndex]
            for heurIndex in eachindex(heur[1])
                heurOpCost = heur[1][heurIndex]
                heurRel = heur[2][heurIndex]

                if ((heurOpCost - dopOpCost)/heurOpCost <= -0.01 && heurRel <= dopRel) || (heurOpCost <= dopOpCost && (heurRel - dopRel)/abs(heurRel) < -0.01)
                    dominated += 1
                    break
                end 
            end
        end
        println(dominated)
        push!(outDict[(i,budget)],dominated)
    end
end

#Instance 5,12 investigation (can be adapted to check (5,24))
index = (5,12)
instance = outDict[index]
exactOpCosts = instance[1][1][2]
exactRels = instance[1][1][3]
exactDesigns = instance[1][1][4]

heurOpCosts = instance[2][1][1]
heurRels = instance[2][1][2]
heurDesigns = instance[2][1][4]
heurDesignsUnique = []
for h in heurDesigns 
    if !(h in heurDesignsUnique)
        push!(heurDesignsUnique, h)
    end
end
heurDesignsUnique

StatsPlots.plot(exactOpCosts, exactRels, seriestype=:scatter, label = "Exact")
StatsPlots.plot!(heurOpCosts, heurRels, seriestype=:scatter, label = "APP")
xlabel!("Operational Costs")
ylabel!("LFR")

exactDesigns[1]
ks = [3,4,2] #max number of copies of each component

#Convert solutions to general integer 
exactDesignsNice = [[Int(sum(exactDesign[1,j,k] for k in 1:ks[j])) for j in 1:3] for exactDesign in exactDesigns]

#Find all unique design solutions
exactDesignsU = []
for e in exactDesignsNice
    if !(e in exactDesignsU)
        push!(exactDesignsU,e)
    end
end

exactDesignsU


#Repair cost variation for instance 6,20
compSet = deepcopy(masterComponentSet[6])
compSet[1].r = 500.0
compSet[2].r = 500.0
compSet = [compSet]
budgets = [20,20]
probParamsPre = ProblemParamsPreM(compSet,budgets) 
probParams = ProblemParamsPostM(probParamsPre)
dop = subsystemBODOP(probParams)
heur = subsystemAPP(probParams) 

StatsPlots.plot(dop[1],dop[2], seriestype=:scatter, markersize = 7, label = "DOP")
StatsPlots.plot!(heur[1],heur[2], seriestype=:scatter, label = "IDDMP (APP)")
xlabel!("Operational Costs")
ylabel!("LFR")

savefig("Instance[6-20]r=500-500.pdf")
