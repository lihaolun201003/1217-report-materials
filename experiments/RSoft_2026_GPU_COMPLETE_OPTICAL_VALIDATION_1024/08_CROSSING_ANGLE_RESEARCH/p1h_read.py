"""Read 2026 P1/H/P2 and source-control receipts after dispatch."""
from p1h_pipeline import process
from p1h_diagnostics import full
from p1h_yaw_read import process as yaw_read
from p1h_arrival_check import process as arrival_read
from p1h_steady import process as steady_read
from p1h_yaw_launch import process as launch_read
from p1h_yaw_kinematics import process as vector_read
from p1h_ramp import process as ramp_read
from p1h_finish import process as finish_read
import sys
if __name__=="__main__":
    process("--verify"in sys.argv)
    full("--verify"in sys.argv)
    yaw_read("--verify"in sys.argv)
    arrival_read("--verify"in sys.argv)
    steady_read("--verify"in sys.argv)
    launch_read("--verify"in sys.argv)
    vector_read("--verify"in sys.argv)
    ramp_read("--verify"in sys.argv)
    finish_read("--verify"in sys.argv)
