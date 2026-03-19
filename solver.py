import sys
import cplex

TOLERANCE = 1e-6


class Instance:
    """Holds all data for a mixed delivery routing instance."""

    def __init__(self):
        self.n = 0
        self.courier_cost = 0
        self.d_max = 0
        self.refrigerated = []
        self.exclusive = []
        self.distances = []
        self.costs = []

    def load(self, filename):
        BIG = 1_000_000
        with open(filename) as f:
            self.n = int(f.readline())
            self.courier_cost = int(f.readline())
            self.d_max = int(f.readline())

            self.distances = [[BIG] * self.n for _ in range(self.n)]
            self.costs     = [[BIG] * self.n for _ in range(self.n)]

            for _ in range(int(f.readline())):
                self.refrigerated.append(int(f.readline()))

            for _ in range(int(f.readline())):
                self.exclusive.append(int(f.readline()))

            for line in f:
                i, j, d, c = map(int, line.split())
                self.distances[i][j] = self.distances[j][i] = d
                self.costs[i][j]     = self.costs[j][i]     = c


# ── Classical TSP model ────────────────────────────────────────────────────────

def _build_classical(prob, inst):
    N, R = inst.n, range(inst.n)

    # Variables: x_ij (binary arc), u_i (MTZ ordering)
    x = [f"x_{i}_{j}" for i in R for j in R if i != j]
    prob.variables.add(names=x, types=["B"] * len(x))
    prob.variables.add(names=["u_0"], types=["I"])
    prob.variables.add(
        names=[f"u_{i}" for i in range(1, N)],
        types=["I"] * (N - 1),
        lb=[1] * (N - 1),
        ub=[N - 1] * (N - 1),
    )

    # Objective: minimize total truck travel cost
    prob.objective.set_linear(
        [(f"x_{i}_{j}", inst.costs[i][j]) for i in R for j in R if i != j]
    )

    # Each customer is visited exactly once
    for i in R:
        out = [f"x_{i}_{j}" for j in R if j != i]
        inn = [f"x_{j}_{i}" for j in R if j != i]
        prob.linear_constraints.add(
            lin_expr=[[out, [1.0] * len(out)]], senses=["E"], rhs=[1.0], names=[f"out_{i}"]
        )
        prob.linear_constraints.add(
            lin_expr=[[inn, [1.0] * len(inn)]], senses=["E"], rhs=[1.0], names=[f"in_{i}"]
        )

    # MTZ subtour elimination: u_i - u_j + (N-1)*x_ij <= N-2  for i,j != 0
    for i in R:
        for j in R:
            if i != j and i != 0 and j != 0:
                prob.linear_constraints.add(
                    lin_expr=[[[f"u_{i}", f"u_{j}", f"x_{i}_{j}"], [1.0, -1.0, float(N - 1)]]],
                    senses=["L"], rhs=[float(N - 2)], names=[f"mtz_{i}_{j}"],
                )
    prob.linear_constraints.add(
        lin_expr=[[["u_0"], [1.0]]], senses=["E"], rhs=[0.0], names=["mtz_0"]
    )


# ── Bicycle (hybrid) model ─────────────────────────────────────────────────────

def _build_bicycle(prob, inst, min_deliveries=False, truck_exclusive=False):
    N, R = inst.n, range(inst.n)

    # Variables
    x    = [f"x_{i}_{j}" for i in R for j in R if i != j]  # truck arcs
    y    = [f"y_{i}"     for i in R]                         # 1 if truck stops at i
    b    = [f"b_{i}_{j}" for i in R for j in R if i != j]   # courier arcs
    bike = [f"bike_{i}"  for i in R]                         # 1 if any courier departs from i
    u    = [f"u_{i}"     for i in R]                         # MTZ ordering (0 if not visited)

    prob.variables.add(names=x,    types=["B"] * len(x))
    prob.variables.add(names=y,    types=["B"] * N)
    prob.variables.add(names=b,    types=["B"] * len(b))
    prob.variables.add(names=bike, types=["B"] * N)
    prob.variables.add(names=u,    types=["I"] * N, lb=[0] * N, ub=[N] * N)
    prob.variables.add(names=["total_bike_customers"], types=["I"], lb=[0], ub=[cplex.infinity])

    # Objective: minimize truck travel + courier cost
    obj = [(f"x_{i}_{j}", inst.costs[i][j]) for i in R for j in R if i != j]
    obj.append(("total_bike_customers", inst.courier_cost))
    prob.objective.set_linear(obj)

    # Truck visits each customer at most once; flow conservation (in = out)
    for i in R:
        out = [f"x_{i}_{j}" for j in R if j != i]
        inn = [f"x_{j}_{i}" for j in R if j != i]
        prob.linear_constraints.add(
            lin_expr=[[out, [1.0] * len(out)]], senses=["L"], rhs=[1.0], names=[f"out_{i}"]
        )
        prob.linear_constraints.add(
            lin_expr=[[inn, [1.0] * len(inn)]], senses=["L"], rhs=[1.0], names=[f"in_{i}"]
        )
        prob.linear_constraints.add(
            lin_expr=[[inn + out, [1.0] * len(inn) + [-1.0] * len(out)]],
            senses=["E"], rhs=[0.0], names=[f"flow_{i}"],
        )

    # y_i = 1 iff truck departs from i (equivalent to truck stopping at i)
    for i in R:
        out = [f"x_{i}_{j}" for j in R if j != i]
        prob.linear_constraints.add(
            lin_expr=[[[f"y_{i}"] + out, [1.0] + [-1.0] * len(out)]],
            senses=["E"], rhs=[0.0], names=[f"y_def_{i}"],
        )

    # MTZ subtour elimination, adapted for partial routes
    for i in R:
        for j in R:
            if i != j and i != 0 and j != 0:
                prob.linear_constraints.add(
                    lin_expr=[[[f"u_{i}", f"u_{j}", f"x_{i}_{j}"], [1.0, -1.0, float(N - 1)]]],
                    senses=["L"], rhs=[float(N - 2)], names=[f"mtz_{i}_{j}"],
                )

    # u_i is 0 if the truck skips i; otherwise it tracks visit order
    for i in R:
        prob.linear_constraints.add(
            lin_expr=[[[f"y_{i}", f"u_{i}"], [1.0, -1.0]]], senses=["L"], rhs=[0.0], names=[f"u_lb_{i}"]
        )
        prob.linear_constraints.add(
            lin_expr=[[[f"y_{i}", f"u_{i}"], [float(-N), 1.0]]], senses=["L"], rhs=[0.0], names=[f"u_ub_{i}"]
        )

    # Every customer must be visited (by truck stop or by courier)
    for j in R:
        cover = [f"y_{j}"] + [f"b_{i}_{j}" for i in R if i != j]
        prob.linear_constraints.add(
            lin_expr=[[cover, [1.0] * len(cover)]], senses=["E"], rhs=[1.0], names=[f"visit_{j}"]
        )

    # Couriers can only depart from truck stops
    for i in R:
        prob.linear_constraints.add(
            lin_expr=[[[f"y_{i}", f"bike_{i}"], [-1.0, 1.0]]],
            senses=["L"], rhs=[0.0], names=[f"bike_from_stop_{i}"],
        )

    # Maximum courier travel distance
    for i in R:
        for j in R:
            if i != j:
                prob.linear_constraints.add(
                    lin_expr=[[[f"b_{i}_{j}"], [inst.distances[i][j]]]],
                    senses=["L"], rhs=[inst.d_max], names=[f"dmax_{i}_{j}"],
                )

    # Refrigeration: at most one refrigerated delivery per courier
    for i in R:
        ref = [f"b_{i}_{j}" for j in inst.refrigerated if j != i]
        if ref:
            prob.linear_constraints.add(
                lin_expr=[[ref + [f"bike_{i}"], [1.0] * len(ref) + [-1.0]]],
                senses=["L"], rhs=[0.0], names=[f"refrig_{i}"],
            )

    # bike_i is active iff at least one courier departs from i
    for i in R:
        deps = [f"b_{i}_{j}" for j in R if j != i]
        prob.linear_constraints.add(
            lin_expr=[[deps + [f"bike_{i}"], [1.0] * len(deps) + [-1.0]]],
            senses=["G"], rhs=[0.0], names=[f"bike_lb_{i}"],
        )
        prob.linear_constraints.add(
            lin_expr=[[deps + [f"bike_{i}"], [1.0] * len(deps) + [-float(N)]]],
            senses=["L"], rhs=[0.0], names=[f"bike_ub_{i}"],
        )

    # total_bike_customers counts the number of stops dispatching couriers
    all_bikes = [f"bike_{i}" for i in R]
    prob.linear_constraints.add(
        lin_expr=[[all_bikes + ["total_bike_customers"], [1.0] * N + [-1.0]]],
        senses=["E"], rhs=[0.0], names=["total_bike_def"],
    )

    # Desirable constraint 1: each courier must perform at least 4 deliveries
    if min_deliveries:
        for i in R:
            deps = [f"b_{i}_{j}" for j in R if j != i]
            prob.linear_constraints.add(
                lin_expr=[[deps + [f"bike_{i}"], [0.25] * len(deps) + [-1.0]]],
                senses=["G"], rhs=[0.0], names=[f"min4_{i}"],
            )

    # Desirable constraint 2: certain customers must be served by the truck
    if truck_exclusive:
        for i in inst.exclusive:
            prob.linear_constraints.add(
                lin_expr=[[[f"y_{i}"], [1.0]]], senses=["E"], rhs=[1.0], names=[f"exclusive_{i}"]
            )


# ── Public API ─────────────────────────────────────────────────────────────────

MODELS = {
    "classical":  dict(bicycle=False),
    "bicycle_00": dict(bicycle=True, min_deliveries=False, truck_exclusive=False),
    "bicycle_10": dict(bicycle=True, min_deliveries=True,  truck_exclusive=False),
    "bicycle_01": dict(bicycle=True, min_deliveries=False, truck_exclusive=True),
    "bicycle_11": dict(bicycle=True, min_deliveries=True,  truck_exclusive=True),
}


def build_model(prob, inst, model="bicycle_00"):
    if model not in MODELS:
        raise ValueError(f"Unknown model '{model}'. Choose from: {list(MODELS)}")
    cfg = MODELS[model]
    if not cfg["bicycle"]:
        _build_classical(prob, inst)
    else:
        _build_bicycle(
            prob, inst,
            min_deliveries=cfg["min_deliveries"],
            truck_exclusive=cfg["truck_exclusive"],
        )
    prob.objective.set_sense(prob.objective.sense.minimize)


def solve(prob, heuristic_effort=1, node_select=2, time_limit=None):
    prob.parameters.mip.strategy.heuristiceffort.set(heuristic_effort)
    prob.parameters.mip.strategy.nodeselect.set(node_select)
    prob.parameters.preprocessing.presolve.set(1)
    if time_limit is not None:
        prob.parameters.timelimit.set(float(time_limit))
    prob.solve()


def print_solution(prob, inst):
    status = prob.solution.get_status_string(prob.solution.get_status())
    obj    = prob.solution.get_objective_value()
    print(f"Objective: {obj}  ({status})")
    names  = prob.variables.get_names()
    values = prob.solution.get_values()
    for name, val in zip(names, values):
        if val > TOLERANCE:
            print(f"  {name} = {val:.6g}")


def main():
    if len(sys.argv) < 2:
        print(f"Usage: python {sys.argv[0]} <instance_file> [model]")
        print(f"  model: {' | '.join(MODELS)}")
        sys.exit(1)

    filename = sys.argv[1]
    model    = sys.argv[2] if len(sys.argv) > 2 else "bicycle_00"

    inst = Instance()
    inst.load(filename)

    prob = cplex.Cplex()
    prob.set_log_stream(None)
    prob.set_results_stream(None)

    build_model(prob, inst, model=model)
    solve(prob)
    print_solution(prob, inst)


if __name__ == "__main__":
    main()
