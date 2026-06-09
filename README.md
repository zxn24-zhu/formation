# EGO-Planner-v2
Swarm Playground, the codebase of the paper "[Swarm of micro flying robots in the wild](https://www.science.org/doi/10.1126/scirobotics.abm5954)".
基于ego_planner-v2的formation编队规划和单机避障的代码，修改了源代码的全局轨迹获取、变成全局A*搜索编队中心路径然后叠加偏移推出三机全局轨迹进行后续跟踪，实现三机协同避障
目前问题：避障轨迹不光滑，容易卡顿，三机无法全程保持严格等边三角形，且用的是全局A*,后续会实现局部A*
# Installation-Free Usage

Please follow the [tutorial PDF file](swarm-playground/[README]_Brief_Documentation_for_Swarm_Playground.pdf) with corresponding videos ([1](swarm-playground/main_ws/WatchMe_main.mp4), [2](swarm-playground/formation_ws/WatchMe_formation.mp4), [3](swarm-playground/tracking_ws/WatchMe_tracking.mp4), [4](swarm-playground/interlaced_flight_ws/WatchMe_interlaced_flights.mp4)) to run the code.

This work was born out of [MINCO](https://github.com/ZJU-FAST-Lab/GCOPTER).


<img src="images/cover.jpg" alt="drawing" width="400"/>
