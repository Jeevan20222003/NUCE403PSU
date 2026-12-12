
import openmc
from openmc_microPWR import build_model
model = build_model(state="CZP", rods="ACI", enr=13.0)
ru = model.geometry.root_universe
# zoom on one fuel pin (offset one pitch from the central guide tube)
ru.plot(origin=(1.26, 0, 0), width=(1.3, 1.3), pixels=(1000, 1000),
        color_by="material").figure.savefig("pin_cell.png", dpi=300)
print("saved pin_cell.png")
