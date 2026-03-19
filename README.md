# Mixed Delivery Route Optimization

A distribution company delivers goods to a set of customers using a single truck. The standard approach is to route the truck through all customers in sequence — a Traveling Salesman Problem (TSP). The question this project addresses is whether a hybrid model, where some deliveries are handed off to bicycle couriers dispatched from selected truck stops, can reduce the total distribution cost. Both approaches are formulated as mixed-integer linear programs (MILP) and solved to global optimality using IBM CPLEX.

## Problem

In the hybrid model, the truck does not visit every customer. It follows a route through a chosen subset of stops, and from each stop one or more bicycle couriers are deployed to serve nearby customers, up to a maximum distance `d_max`. Every customer must receive exactly one delivery — either directly from the truck or from a courier. The total cost is the sum of truck travel costs along the route plus a fixed cost per courier hired (proportional to the number of customers served by bicycle). The objective is to minimize this total cost over the joint choice of truck route and courier assignments.

Two constraints are always enforced: a courier can only depart from a stop the truck has visited, and a courier can only reach customers within `d_max`. A refrigeration constraint further requires that each individual courier carries at most one refrigerated delivery, to preserve cold chain integrity.

Two additional constraints are optional and can be toggled independently. The first requires each hired courier to serve at least 4 customers, to justify the hiring cost. The second designates certain customers as truck-exclusive, meaning they must be served directly by the truck — useful for oversized or high-priority orders. All combinations of these optional constraints are modeled and compared to quantify their cost impact.

## Models

| Model | Description |
|-------|-------------|
| `classical` | Pure TSP — truck visits all customers. Baseline. |
| `bicycle_00` | Hybrid model, no optional constraints. |
| `bicycle_10` | Hybrid + minimum 4 deliveries per courier. |
| `bicycle_01` | Hybrid + truck-exclusive customers. |
| `bicycle_11` | Hybrid + both optional constraints. |

The truck route in both the classical and hybrid models uses Miller-Tucker-Zemlin (MTZ) subtour elimination. In the hybrid model, the MTZ formulation is adapted to handle partial routes, since the truck visits only a subset of customers. Flow conservation constraints are added to ensure the truck route is coherent — the truck cannot arrive at a stop without also departing from it.

## Variables

| Variable | Type | Description |
|----------|------|-------------|
| `x_ij` | binary | 1 if the truck travels from customer i to j |
| `y_i` | binary | 1 if the truck stops at customer i |
| `b_ij` | binary | 1 if a courier goes from stop i to customer j |
| `bike_i` | binary | 1 if any courier departs from stop i |
| `u_i` | integer | MTZ ordering variable; 0 if the truck skips i |
| `total_bike_customers` | integer | total customers served by couriers |

## Analysis and experiments

The full experimentation — including all test instances, plots, and detailed discussion of the results — is documented in [Report.pdf](Report.pdf).

## Results summary

The bicycle model consistently outperforms the classical TSP when the cost per courier is below a threshold — around 14 units in the tested instances. Above that threshold, deploying couriers is no longer beneficial and both models converge to the same solution. The savings are fairly stable across different spatial distributions of customers (random vs. clustered), contrary to the intuition that dense clusters would strongly favor the bicycle model.

Regarding scalability, the classical model converges faster for small instances, but the advantage narrows at larger scales. For instances with 150 or more customers, convergence within 30 minutes is not guaranteed for any of the models tested. Higher CPLEX heuristic effort (level 4) helps on medium-sized instances but can backfire on large ones where it spends time finding incumbents rather than pruning the tree. Node selection strategy 1 (best bound) works better for instances with few clusters, while strategy 3 (deeper per-node evaluation) is preferable with many clusters.

Adding the optional constraints raises cost noticeably only when the unconstrained model already finds it beneficial to use couriers. When the optimal solution does not use couriers — because the courier cost is too high or `d_max` is too small — the constraints have no effect on the objective.

## Usage

```bash
python solver.py <instance_file> [model]
```

The `model` argument defaults to `bicycle_00` if omitted.

```bash
# Run the hybrid model on the provided sample instance
python solver.py instances/10customers_3clusters.csv bicycle_00

# Run the classical TSP baseline
python solver.py instances/10customers_3clusters.csv classical

# Hybrid model with both optional constraints
python solver.py instances/10customers_3clusters.csv bicycle_11
```

The solver prints the objective value, solution status, and all non-zero variables.

## Instance format

```
<n_customers>
<courier_cost_per_customer>
<d_max>
<n_refrigerated_customers>
[refrigerated customer ids, one per line]
<n_exclusive_customers>
[exclusive customer ids, one per line]
<i> <j> <distance_ij> <truck_cost_ij>    (one line per pair)
```

Customer IDs are 0-indexed (0 to n − 1). Any pair not listed is assigned distance and cost of 1,000,000, effectively preventing that arc from being used.