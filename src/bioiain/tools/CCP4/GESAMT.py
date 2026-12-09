import os, sys, json, xmltodict

import subprocess
from ...utilities.logging import log
from ...utilities.exceptions import *
from ...utilities import *
from ...base import Entity

from . import CCP4_PATH









def superpose_multiple(path_list, file_name="multiple_superposition.pdb", save_folder=None, gesamt_cmd="gesamt", use_temp=True):
    import subprocess
    raise NotImplementedError("GESAMT.superpose_multiple() is under revision")
    if save_folder is None:
        if use_temp:
            save_folder = os.path.join(TEMP_FOLDER, "gesamt")
        else:
            save_folder = os.path.join(SUBDIR_NAME, "gesamt")
    os.makedirs(save_folder, exist_ok=True)

    out_path = os.path.join(save_folder, file_name)

    super_line = [gesamt_cmd, *path_list, "-o", out_path]
    gesamt_out = subprocess.run(super_line, capture_output=True, text=True)
    if "show_gesamt" in vars:
        if not (len(vars.do_only) == 0 or vars.do_only is None):
            print(gesamt_out.stdout)
            print(gesamt_out.stderr)
    if vars.verbose:
        print(gesamt_out.stdout)

    data = {"out_path": out_path}
    return data

def superpose_many_chains(align_dict, file_name="multiple_chain_superposition.pdb", save_folder=None, gesamt_cmd="gesamt", use_temp=True):
    print("Superposing with GESAMT", len(align_dict.keys()), "structures")
    raise NotImplementedError("GESAMT.superpose_many_chains() is under revision")
    import subprocess
    if save_folder is None:
        if use_temp:
            save_folder = os.path.join(TEMP_FOLDER, "gesamt")
        else:
            save_folder = os.path.join(SUBDIR_NAME, "gesamt")
    os.makedirs(save_folder, exist_ok=True)

    out_path = os.path.join(save_folder, file_name)
    #sele_str = " ".join(["{} -d {}".format(pdb, chain) for pdb, chain in align_dict.values()])
    sele = []
    for key, value in align_dict.items():
        sele.append(value[0])
        sele.append("-s")
        sele.append(value[1])

    #sele = [s + [d[0], "-d", d[1]] for d in align_dict.values()]
    #print("SELE")
    #print(sele)
    super_line = [gesamt_cmd, *sele, "-o", out_path,"-o-*s", "-view", "-nthreads=auto"]

    #print("LINE")
    #print(super_line)
    gesamt_out = subprocess.run(super_line, capture_output=True, text=True)
    if "--show-gesamt" in sys.argv:
        print(gesamt_out.stdout)
        print(gesamt_out.stderr)

    data = {"out_path": out_path}
    return data






def superpose_single(fixed, moving, output_folder=None, save_folder=None, gesamt_cmd="gesamt", use_temp=True, overwrite=None):
    import subprocess
    from ...utilities.strings import get_digits
    if overwrite is None:
        overwrite = use_temp
    if save_folder is None:
        if use_temp:
            save_folder = os.path.join(TEMP_FOLDER, "gesamt")
        else:
            save_folder = os.path.join(SUBDIR_NAME, "gesamt")
    if output_folder is None:
        if use_temp:
            output_folder = os.path.join(TEMP_FOLDER, "gesamt", "maps")
        else:
            output_folder = os.path.join(SUBDIR_NAME, "gesamt", "maps")
    os.makedirs(save_folder, exist_ok=True)
    os.makedirs(output_folder, exist_ok=True)

    if isinstance(fixed, Entity):
        fixed = fixed.path()
    if isinstance(moving, Entity):
        moving = moving.path()

    if overwrite:
        id = "temp-superpose"
    else:
        id = os.path.basename(fixed).split(".")[0]+"-"+os.path.basename(moving).split(".")[0]

    #print(id)
    out_path =  os.path.join(save_folder, id + ".pdb")
    super_line = [gesamt_cmd, fixed, moving, "-o", out_path ]
    #print(super_line)
    gesamt_out = subprocess.run(super_line, capture_output=True, text=True)
    if "--show-gesamt" in sys.argv:
        print(gesamt_out.stdout)
        print(gesamt_out.stderr)

    map_path = os.path.join(output_folder, f"{id}.map.json")
    data = {"out_path": out_path, "map_path": map_path}
    t_matrix_lines = 0
    centroid_lines = 0
    data["map"] =[]
    for line in gesamt_out.stdout.splitlines():
        #print(centroid_lines, line)
        if "Q-score" in line:
            data["q_score"] = float(line.split(":")[1])
        if "RMSD" in line:
            data["rmsd"] = float(line.split(":")[1])
        if "Aligned residues" in line:
            data["aligned_residues"] = int(line.split(":")[1])
        if "Sequence Id:" in line:
            data["identity"] = float(line.split(":")[2])
        if t_matrix_lines > 0:
            l = line.split()
            data["t_matrix"]["Rx"].append(float(l[0]))
            data["t_matrix"]["Ry"].append(float(l[1]))
            data["t_matrix"]["Rz"].append(float(l[2]))
            data["t_matrix"]["T"].append(float(l[3]))
            t_matrix_lines -= 1
        if "Rx" in line:
            data["t_matrix"] = {"Rx": [],"Ry": [],"Rz": [], "T": []}
            t_matrix_lines = 3
        if "FIXED |" in line:
            data["nres"] = int(line.split("|")[1])
        if "MOVING |" in line:
            data["ref_nres"] = int(line.split("|")[1])

        if centroid_lines > 0 :
            if "FIXED" in line:
                l = line.split()
                data["centroids"]["self"] = [float(i) for i in l[1:4]]
            elif "MOVING" in line:
                l = line.split()
                data["centroids"]["reference"] = [float(i) for i in l[1:4]]
            elif "Distance" in line:
                data["centroids"]["distance"] = float(line.split(":")[1])

            elif "cosines" in line:
                l = line.split(":")[1]
                l = l.split()
                data["centroids"]["cosines"] = [float(i) for i in l]
            elif "Angle between" in line:
                data["centroids"]["angle"] = float(line.split(":")[1])
        if "CENTROIDS" in line:
            centroid_lines = 8
            data["centroids"] = {}

        if "Polar angles" in line:
            l = line.split(":")
            data["ccp4_angles"] = {"polar": [float(i) for i in l[1].split()]}
        if "Euler angles" in line:
            l = line.split(":")
            data["ccp4_angles"]["euler"] = [float(i) for i in l[1].split()]
        if "Orthogonal translation" in line:
            l = line.split(":")
            data["ccp4_angles"]["translation"] = [float(i) for i in l[1].split()]

        if line.endswith("|") and line.startswith("|"):
            l = line.split("|")
            if len(l) != 5:
                continue
            res1 = l[1].replace(" ", "")#.split(" ")[-2]
            dist = l[2][4:8]
            res2 = l[3].replace(" ", "")#.split(" ")[-2]
            if res1 == "":
                res1 = None
            else:
                res1 = get_digits(res1, allow=[], integer= True)
            if res2 == "":
                res2 = None
            else:
                res2 = get_digits(res2, allow=[], integer=True)
            if dist == "    ":
                dist = None
            #print(res1, dist, res2)
            if not (res1 is None and res2 is None):
                data["map"].append({"res1": res1, "res2": res2, "distance": dist})

        centroid_lines -=1

    json.dump(data["map"], open(map_path, "w"), indent=4)
    log(3, f"Superposed: {id}, map save to: {map_path}")

    return data

def parse_map(fixed, moving, raw_map):
    if not type(raw_map) is dict:
        raw_map = json.load(open(raw_map))
    fixed_to_moving = {}
    moving_to_fixed = {}
    fixed_residues = {res.resnum:res.resnum for res in fixed.residues()}
    moving_residues = {res.resnum:res.resnum for res in moving.residues()}
    #print(moving_residues)
    for row in raw_map:
        if row["res1"] is not None:
            if row["res2"] is not None: 
                fixed_to_moving[row["res1"]] = moving_residues.get(row["res2"], None)
            else:
                fixed_to_moving[row["res1"]] = None

        if row["res2"] is not None:
            if row["res1"] is not None:
                moving_to_fixed[row["res2"]] = fixed_residues.get(row["res1"], None)
            else:
                moving_to_fixed[row["res2"]] = None

    return fixed_to_moving, moving_to_fixed
