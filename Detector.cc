#include "Detector.h"
#include "Tools.h"
#include "Event.h"
#include "IceModel.h"
#include "Settings.h"

#include <iostream>
#include <fstream>
#include <memory>
#include <zlib.h>
#include <sstream>
#include <math.h>
#include <string>
#include <stdio.h>
#include <stdlib.h>
#include <sys/stat.h>
#include <stdexcept>
#include <complex>
#include "Constants.h"
#include "TF1.h"

#ifdef ARA_UTIL_EXISTS
#include "AraGeomTool.h"
#endif

ClassImp(Detector);
ClassImp(Parameters);
ClassImp(InstalledStation);
ClassImp(Surface_antenna);
ClassImp(Antenna);
ClassImp(Antenna_string);
ClassImp(ARA_station);


Detector::Detector() {
    //Default constructor
}


Detector::Detector(Settings * settings1, IceModel * icesurface, string setupfile) {

    icemodel = icesurface;
    replicate2024_gain_extrap = (settings1->REPLICATE_2024_GAIN_EXTRAP > 0);

    double freqstep = 1. / (double)(settings1 -> NFOUR / 2) / (settings1 -> TIMESTEP);

    NFOUR = settings1 -> NFOUR;
    TIMESTEP = settings1 -> TIMESTEP;

    NoiseFig_numCh = 16;

    for (int i = 0; i < settings1 -> NFOUR / 4; i++) {
        freq_forfft.push_back((double) i * freqstep); // even numbers
        freq_forfft.push_back((double) i * freqstep); // odd numbers
    }
    for (int i = settings1 -> NFOUR / 4; i < settings1 -> NFOUR / 2; i++) {
        freq_forfft.push_back((double) i * freqstep); // even numbers
        freq_forfft.push_back((double) i * freqstep); // odd numbers
    }
    // end of settings freq_forfft

    //set mode ex) mode 0 = testbed,
    // mode 1 = ARA_1
    // mode 2 = ARA_2
    // mode 3 = ARA_37
    int mode = settings1 -> DETECTOR;
    Detector_mode = mode;

    int string_id = -1;
    int antenna_id = 0;

    ARA_station temp_station;
    Antenna_string temp;
    Antenna_string temp_string;
    Antenna temp_antenna;
    Surface_antenna temp_surface;

    params.number_of_strings = 0;
    params.number_of_antennas = 0;

    //initialize few params values.
    params.DeployedStations = 4;
    //end initialize

    //Parameters to use if using Arianna_WIPLD_hpol.dat
    if (settings1 -> ANTENNA_MODE == 2) { 
        params.DeployedStations = 4;
    }
    
    //copy freq_width, freq_init in params to Detector freq_width, freq_init
    freq_step = params.freq_step;
    ang_step = params.ang_step;
    freq_width = params.freq_width;
    freq_init = params.freq_init;
    //end copy

    string testbed_file = "testbed_info.txt";
    string ARA_N_file = setupfile;
    string ARA37_file = setupfile;

    string line, label;

    // setup installed station information
    // setup actual installed staion information regardless of what DETECTOR mode is in use
    SetupInstalledStations(settings1);


    if (mode == 0) {
        cout << "\n\tDector mode 0 : testbed" << endl;
        ifstream testbed(testbed_file.c_str());
        cout << "We use " << testbed_file.c_str() << " as antenna info." << endl;

        if (testbed.is_open()) {
            while (testbed.good()) {
                getline(testbed, line);

                if (line[0] != "/" [0]) {
                    label = line.substr(0, line.find_first_of("="));

                    if (label == "number_of_strings") {
                        params.number_of_strings = atoi(line.substr(line.find_first_of("=") + 1).c_str());
                        for (int i = 0; i < (int) params.number_of_strings; i++) {
                            strings.push_back(temp);
                        }
                        cout << "read numner_of_strings" << endl;
                    } 
                    else if (label == "antenna_string") {
                        string_id++;
                        antenna_id = 0;
                        cout << "read antenna_string" << endl;
                    } 
                    else if (label == "x") {
                        strings[string_id].SetX(atof(line.substr(line.find_first_of("=") + 1).c_str()));
                        cout << "read x : " << (double) strings[string_id].GetX() << " string_id : " << string_id << endl;
                    } 
                    else if (label == "y") {
                        strings[string_id].SetY(atof(line.substr(line.find_first_of("=") + 1).c_str()));
                        cout << "read y : " << (double) strings[string_id].GetY() << " string_id : " << string_id << endl;
                    } 
                    else if (label == "z") {
                        strings[string_id].antennas.push_back(temp_antenna);
                        strings[string_id].antennas[antenna_id].SetZ(atof(line.substr(line.find_first_of("=") + 1, line.find_first_of(",")).c_str()));
                        strings[string_id].antennas[antenna_id].type = atoi(line.substr(line.find_first_of(",") + 1).c_str());
                        cout << "read z : " << (double) strings[string_id].antennas[antenna_id].GetZ() << " string_id : " << string_id << " antenna_id : " 
                             << antenna_id << " type : " << (int) strings[string_id].antennas[antenna_id].type << endl;
                        antenna_id++;
                        params.number_of_antennas++;
                    }

                }
            }
            testbed.close();
        } 
        else {
            cout << "Unable to open antenna array file !" << endl;
        }

        // testbed version of FlattoEarth_ARA 
        // strings and antennas on the strings use geoid surface!
        double Dist = 0.; //for sqrt(x^2 + y^2)
        double R1 = icesurface -> Surface(0., 0.); // from core of earth to surface at theta, phi = 0.
        double theta_tmp;
        double phi_tmp;

        // set same theta, phi to all antennas in same string
        for (int i = 0; i < strings.size(); i++) {

            Dist = sqrt(pow(strings[i].GetX(), 2) + pow(strings[i].GetY(), 2));
            theta_tmp = Dist / R1; // assume R1 is constant (which is not)
            phi_tmp = atan2(strings[i].GetY(), strings[i].GetX());

            if (phi_tmp < 0.) { 
                phi_tmp += 2. * PI;
            }

            // set theta, phi for strings.
            strings[i].SetThetaPhi(theta_tmp, phi_tmp);
            //set R for strings.
            strings[i].SetR(icesurface -> Surface(strings[i].Lon(), strings[i].Lat()));

            cout << "R, Theta, Phi : " << strings[i].R() << " " << strings[i].Theta() << " " << strings[i].Phi() << endl;

            // set antennas r, theta, phi
            for (int j = 0; j < antenna_id; j++) { 
                strings[i].antennas[j].SetRThetaPhi(strings[i].R() + strings[i].antennas[j].GetZ(), strings[i].Theta(), strings[i].Phi());
            }
        }

    } // if mode == 0 
    
    /////////////////////////////////////////////////////////////////////////////
    else if (mode == 1) {
        ifstream ARA_N(ARA_N_file.c_str());

        // initialize info
        params.number_of_stations = 1;
        params.number_of_strings_station = 4; // ARA-1 has 4 strings
        params.number_of_antennas_string = 4; // 4 antennas on each strings
        params.number_of_surfaces_station = 4;

        params.core_x = 10000.;
        params.core_y = 10000.;
        double R_string = 10.; // all units are in meter
        double R_surface = 60.;
        double z_max = 200.;
        double z_btw = 10.;
        double z_btw_array[6]; // assume there will be less than 6 bore hole antennas at each string
        // these z_btw array will be used when settings->BH_ANT_SEP_DIST_ON=1 case
        for (int i = 0; i < 6; i++) {
            if (i == 0) { 
                z_btw_array[i] = 0.;
            }
            else if (i == 1) { 
                z_btw_array[i] = 2.;
            }
            else if (i == 2) { 
                z_btw_array[i] = 15.;
            }
            else if (i == 3) {
                z_btw_array[i] = 2.;
            }
            else { 
                z_btw_array[i] = z_btw;
            }
        }
        double z_btw_total;
        params.stations_per_side = 4; // total 37 stations
        params.station_spacing = 2000.; // 2km spacing
        params.antenna_orientation = 0; // all antenna facing x
        params.bore_hole_antenna_layout = settings1 -> BORE_HOLE_ANTENNA_LAYOUT;
        // finish initialization

        // Read new parameters if there are...
        if (ARA_N.is_open()) {
            while (ARA_N.good()) {
                getline(ARA_N, line);

                if (line[0] != "/" [0]) {
                    label = line.substr(0, line.find_first_of("="));

                    if (label == "core_x") {
                        params.core_x = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read core_x" << endl;
                    } 
                    else if (label == "core_y") {
                        params.core_y = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read core_y" << endl;
                    } 
                    else if (label == "R_string") {
                        R_string = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read R_string" << endl;
                    } 
                    else if (label == "R_surface") {
                        R_surface = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read R_surface" << endl;
                    } 
                    else if (label == "z_max") {
                        z_max = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read z_max" << endl;
                    } 
                    else if (label == "z_btw") {
                        z_btw = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read z_btw" << endl;
                    } 
                    else if (label == "z_btw01") {
                        z_btw_array[1] = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read z_btw bh ant0 and ant1" << endl;
                    } 
                    else if (label == "z_btw12") {
                        z_btw_array[2] = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read z_btw bh ant1 and ant2" << endl;
                    } 
                    else if (label == "z_btw23") {
                        z_btw_array[3] = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read z_btw bh ant2 and ant3" << endl;
                    } 
                    else if (label == "z_btw34") {
                        z_btw_array[4] = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read z_btw bh ant3 and ant4" << endl;
                    } 
                    else if (label == "z_btw45") {
                        z_btw_array[5] = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read z_btw bh ant4 and ant5" << endl;
                    } 
                    else if (label == "number_of_stations") {
                        params.number_of_stations = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read stations_per_side" << endl;
                    } 
                    else if (label == "station_spacing") {
                        params.station_spacing = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read station_spacting" << endl;
                    } 
                    else if (label == "antenna_orientation") {
                        params.antenna_orientation = atoi(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read antenna_orientation" << endl;
                    } 
                    else if (label == "number_of_strings_station") {
                        params.number_of_strings_station = atoi(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read number of strings" << endl;
                    } 
                    else if (label == "number_of_antennas_string") {
                        params.number_of_antennas_string = atoi(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read number of antennas per string" << endl;
                    }
                }
            }
            ARA_N.close();
        }
        // finished reading new parameters

        // set number of antennas in a string
        if (params.bore_hole_antenna_layout == 0) { // VHVH layout
            params.number_of_antennas_string = 4;
        } 
        else if (params.bore_hole_antenna_layout == 1) { // VHV layout
            params.number_of_antennas_string = 3;
        } 
        else if (params.bore_hole_antenna_layout == 2) { // VHVV layout
            params.number_of_antennas_string = 4;
        } 
        else if (params.bore_hole_antenna_layout == 3) { // VHHH layout
            params.number_of_antennas_string = 4;
        } 
        else if (params.bore_hole_antenna_layout == 4) { // VHH layout
            params.number_of_antennas_string = 3;
        } 
        else if (params.bore_hole_antenna_layout == 5) { // VVVV layout
            params.number_of_antennas_string = 4;
        } 
        else if (params.bore_hole_antenna_layout == 6) { // VV layout
            params.number_of_antennas_string = 2;
        } 
        else if (params.bore_hole_antenna_layout == 7) { // V layout
            params.number_of_antennas_string = 1;
        }

        // calculate number of stations, strings, antennas 
        params.number_of_strings = params.number_of_stations * params.number_of_strings_station;
        params.number_of_antennas = params.number_of_strings * params.number_of_antennas_string;

        // prepare vectors
        for (int i = 0; i < params.number_of_stations; i++) {
            stations.push_back(temp_station);

            for (int j = 0; j < params.number_of_surfaces_station; j++) { 
                stations[i].surfaces.push_back(temp_surface);
            }

            for (int k = 0; k < params.number_of_strings_station; k++) {
                stations[i].strings.push_back(temp_string);

                for (int l = 0; l < params.number_of_antennas_string; l++) { 
                    stations[i].strings[k].antennas.push_back(temp_antenna);
                }
            }
        }
        // end prepare vectors

        // for ARA-37 (or more than 1 station case), need code for setting position for all 37 stations here!
        int station_count = 0;

        int side_step;

        double next_dir = PI * 2. / 3;

        for (int istation = 0; istation < stations.size(); istation++) {
            stations[istation].StationID = istation;

            if (station_count < stations.size() - 1) {

                if (station_count < 6) { // first layer
                    stations[station_count].SetX(params.core_x + (double) params.station_spacing * cos((PI / 3.) * (double) station_count));
                    stations[station_count].SetY(params.core_y + (double) params.station_spacing * sin((PI / 3.) * (double) station_count));
                } 
                else if (station_count < 18) { // second layer

                    // if the first outter layer station
                    if (station_count == 6) {
                        side_step = 2;
                        stations[station_count].SetX(params.core_x + (double) params.station_spacing * 2.);
                        stations[station_count].SetY(params.core_y);
                    }
                    // after first station
                    else {
                        if (side_step > 0) {
                            stations[station_count].SetX(stations[station_count - 1].GetX() + (double) params.station_spacing * cos(next_dir));
                            stations[station_count].SetY(stations[station_count - 1].GetY() + (double) params.station_spacing * sin(next_dir));
                            side_step--;
                        } 
                        else {
                            side_step = 1;
                            next_dir += PI / 3.; // rotate
                            stations[station_count].SetX(stations[station_count - 1].GetX() + (double) params.station_spacing * cos(next_dir));
                            stations[station_count].SetY(stations[station_count - 1].GetY() + (double) params.station_spacing * sin(next_dir));
                        }
                    }
                } 
                else if (station_count < 36) { // third layer

                    // if the first outter layer station
                    if (station_count == 6) {
                        side_step = 3;
                        stations[station_count].SetX(params.core_x + (double) params.station_spacing * 3.);
                        stations[station_count].SetY(params.core_y);
                    }
                    // after first station
                    else {
                        if (side_step > 0) {
                            stations[station_count].SetX(stations[station_count - 1].GetX() + (double) params.station_spacing * cos(next_dir));
                            stations[station_count].SetY(stations[station_count - 1].GetY() + (double) params.station_spacing * sin(next_dir));
                            side_step--;
                        } 
                        else {
                            side_step = 2;
                            next_dir += PI / 3.; // rotate
                            stations[station_count].SetX(stations[station_count - 1].GetX() + (double) params.station_spacing * cos(next_dir));
                            stations[station_count].SetY(stations[station_count - 1].GetY() + (double) params.station_spacing * sin(next_dir));
                        }
                    }

                }

                station_count++;
            } 
            else if (station_count < (int) stations.size()) {
                stations[station_count].SetX(params.core_x);
                stations[station_count].SetY(params.core_y);
                station_count++;
            } 
            else {
                cout << "\n\tError, too many stations !" << endl;
            }
        }
        // finished setting all stations' position

        if (station_count != (int) params.number_of_stations) {
            cout << "\n\tError, the number of stations initialized doesn't match the number requested!" << endl;
        }
  
        // set antenna values from parameters
        // set station positions
        if (settings1 -> READGEOM == 0) { // use idealized geometry

            for (int i = 0; i < stations.size(); i++) {

                // set string postions based on station position
                stations[i].strings[0].SetX(stations[i].GetX() - (R_string * cos(PI / 4.)));
                stations[i].strings[0].SetY(stations[i].GetY() + (R_string * sin(PI / 4.)));

                stations[i].strings[1].SetX(stations[i].GetX() + (R_string * cos(PI / 4.)));
                stations[i].strings[1].SetY(stations[i].GetY() + (R_string * sin(PI / 4.)));

                stations[i].strings[2].SetX(stations[i].GetX() - (R_string * cos(PI / 4.)));
                stations[i].strings[2].SetY(stations[i].GetY() - (R_string * sin(PI / 4.)));

                stations[i].strings[3].SetX(stations[i].GetX() + (R_string * cos(PI / 4.)));
                stations[i].strings[3].SetY(stations[i].GetY() - (R_string * sin(PI / 4.)));

                // set antenna postions in borehole
                // and set type (h or v pol antenna) and set orientation (facing x or y)
                if (params.bore_hole_antenna_layout == 0 || params.bore_hole_antenna_layout == 1) {

                    for (int j = 0; j < stations[i].strings.size(); j++) {
                        for (int k = 0; k < stations[i].strings[j].antennas.size(); k++) {

                            if (settings1 -> BH_ANT_SEP_DIST_ON == 0) {
                                stations[i].strings[j].antennas[k].SetZ(-z_max + z_btw * k);
                            }
                            else if (settings1 -> BH_ANT_SEP_DIST_ON == 1) {
                                z_btw_total = 0.;
                                for (int l = 0; l < k + 1; l++) 
                                    z_btw_total += z_btw_array[l];
                                
                                stations[i].strings[j].antennas[k].SetZ(-z_max + z_btw_total);
                            }

                            if (k % 2 == 0) {
                                stations[i].strings[j].antennas[k].type = 0; // v-pol
                            }
                            else {
                                stations[i].strings[j].antennas[k].type = 1; // h-pol
                            }

                            if (params.antenna_orientation == 0) {  // all borehole antennas facing same x
                                stations[i].strings[j].antennas[k].orient = 0;
                            }
                            else if (params.antenna_orientation == 1) { // borehole antennas one next facing different way
                                if (j == 0 || j == 3) {
                                    if (k == 0 || k == 1) { 
                                        stations[i].strings[j].antennas[k].orient = 0;
                                    }
                                    else { 
                                        stations[i].strings[j].antennas[k].orient = 1;
                                    }
                                }
                                else {
                                    if (k == 0 || k == 1) { 
                                        stations[i].strings[j].antennas[k].orient = 1;
                                    }
                                    else { 
                                        stations[i].strings[j].antennas[k].orient = 0;
                                    }
                                }

                            } // end facing different. I know it only works with 4 strings, 4 antennas on each strings but couldn't find a better way than this. -Eugene
                        }
                    }

                } // end if bore hole antenna layout = 0 or 1 (where VHVH way but different numbers)
                else if (params.bore_hole_antenna_layout == 2) { // it's V-H-V-V

                    for (int j = 0; j < stations[i].strings.size(); j++) {
                        for (int k = 0; k < stations[i].strings[j].antennas.size(); k++) {

                            if (settings1 -> BH_ANT_SEP_DIST_ON == 0) {
                                stations[i].strings[j].antennas[k].SetZ(-z_max + z_btw * k);
                            }
                            else if (settings1 -> BH_ANT_SEP_DIST_ON == 1) {
                                z_btw_total = 0.;
                                for (int l = 0; l < k + 1; l++) 
                                    z_btw_total += z_btw_array[l];
                                
                                stations[i].strings[j].antennas[k].SetZ(-z_max + z_btw_total);
                            }

                            if (k == 1){  // only the second antenna is H pol
                                stations[i].strings[j].antennas[k].type = 1; // h-pol
                            }
                            else { // other antennas are V pol
                                stations[i].strings[j].antennas[k].type = 0; // v-pol
                            }

                            if (params.antenna_orientation == 0) { // all borehole antennas facing same x
                                stations[i].strings[j].antennas[k].orient = 0;
                            }
                            else if (params.antenna_orientation == 1) { // borehole antennas one next facing different way
                                if (j == 0 || j == 3) {
                                    if (k == 0 || k == 1) {
                                        stations[i].strings[j].antennas[k].orient = 0;
                                    }
                                    else { 
                                        stations[i].strings[j].antennas[k].orient = 1;
                                    }
                                } 
                                else {
                                    if (k == 0 || k == 1) { 
                                        stations[i].strings[j].antennas[k].orient = 1;
                                    }
                                    else { 
                                        stations[i].strings[j].antennas[k].orient = 0;
                                    }
                                }

                            } // end facing different. I know it only works with 4 strings, 4 antennas on each strings but couldn't find a better way than this. -Eugene
                        }
                    }

                } // end if bore hole antenna layout = 2 (where VHVV way but different numbers)
                else if (params.bore_hole_antenna_layout == 3 || params.bore_hole_antenna_layout == 4) { // it's V-H-H-H or V-H-H

                    for (int j = 0; j < stations[i].strings.size(); j++) {
                        for (int k = 0; k < stations[i].strings[j].antennas.size(); k++) {

                            if (settings1 -> BH_ANT_SEP_DIST_ON == 0) {
                                stations[i].strings[j].antennas[k].SetZ(-z_max + z_btw * k);
                            }
                            else if (settings1 -> BH_ANT_SEP_DIST_ON == 1) {
                                z_btw_total = 0.;
                                for (int l = 0; l < k + 1; l++) { 
                                    z_btw_total += z_btw_array[l];
                                }
                                
                                stations[i].strings[j].antennas[k].SetZ(-z_max + z_btw_total);
                            }

                            if (k == 0) {  // only the first antenna is V pol
                                stations[i].strings[j].antennas[k].type = 0; // v-pol
                            }
                            else {  // other antennas are H pol
                                stations[i].strings[j].antennas[k].type = 1; // h-pol
                            }

                            if (params.antenna_orientation == 0) {  // all borehole antennas facing same x
                                stations[i].strings[j].antennas[k].orient = 0;
                            }
                            else if (params.antenna_orientation == 1) { // borehole antennas one next facing different way
                                if (j == 0 || j == 3) {
                                    if (k == 0 || k == 1) { 
                                        stations[i].strings[j].antennas[k].orient = 0;
                                    }
                                    else {
                                        stations[i].strings[j].antennas[k].orient = 1;
                                    }
                                } 
                                else {
                                    if (k == 0 || k == 1) {
                                        stations[i].strings[j].antennas[k].orient = 1;
                                    }
                                    else { 
                                        stations[i].strings[j].antennas[k].orient = 0;
                                    }
                                }

                            } // end facing different. I know it only works with 4 strings, 4 antennas on each strings but couldn't find a better way than this. -Eugene
                        }
                    }

                } // end if bore hole antenna layout = 3 (where VHHH way)
                else if (params.bore_hole_antenna_layout == 5 ||
                         params.bore_hole_antenna_layout == 6 ||
                         params.bore_hole_antenna_layout == 7) 
                { // it's V-V-V-V or V-V or V

                    for (int j = 0; j < stations[i].strings.size(); j++) {
                        for (int k = 0; k < stations[i].strings[j].antennas.size(); k++) {

                            if (settings1 -> BH_ANT_SEP_DIST_ON == 0) {
                                stations[i].strings[j].antennas[k].SetZ(-z_max + z_btw * k);
                            }

                            else if (settings1 -> BH_ANT_SEP_DIST_ON == 1) {
                                z_btw_total = 0.;
                                for (int l = 0; l < k + 1; l++) { 
                                    z_btw_total += z_btw_array[l];
                                }
                                
                                stations[i].strings[j].antennas[k].SetZ(-z_max + z_btw_total);
                            }

                            stations[i].strings[j].antennas[k].type = 0; // all antennas v-pol			  

                            if (params.antenna_orientation == 0) {  // all borehole antennas facing same x
                                stations[i].strings[j].antennas[k].orient = 0;
                            }
                            else if (params.antenna_orientation == 1) { // borehole antennas one next facing different way
                                if (j == 0 || j == 3) {
                                    if (k == 0 || k == 1) { 
                                        stations[i].strings[j].antennas[k].orient = 0;
                                    }
                                    else {
                                        stations[i].strings[j].antennas[k].orient = 1;
                                    }
                                } 
                                else {
                                    if (k == 0 || k == 1) { 
                                        stations[i].strings[j].antennas[k].orient = 1;
                                    }
                                    else {
                                        stations[i].strings[j].antennas[k].orient = 0;
                                    }
                                }

                            } // end facing different. I know it only works with 4 strings, 4 antennas on each strings but couldn't find a better way than this. -Eugene
                        }
                    }

                } // end if bore hole antenna layout = 5,6,7 (VVVV, VV, V)

                // set surface antenna postions
                stations[i].surfaces[0].SetX(stations[i].GetX() + (R_surface * cos(PI / 3.)));
                stations[i].surfaces[0].SetY(stations[i].GetY() + (R_surface * sin(PI / 3.)));

                stations[i].surfaces[1].SetX(stations[i].GetX() + (R_surface * cos(-PI / 3.)));
                stations[i].surfaces[1].SetY(stations[i].GetY() + (R_surface * sin(-PI / 3.)));

                stations[i].surfaces[2].SetX(stations[i].GetX() + (R_surface * cos(PI)));
                stations[i].surfaces[2].SetY(stations[i].GetY());

                stations[i].surfaces[3].SetX(stations[i].GetX());
                stations[i].surfaces[3].SetY(stations[i].GetY());

                stations[i].number_of_antennas = params.number_of_strings_station * params.number_of_antennas_string;

            } // loop over stations i

            // for idealized geometry, number of antennas in a station is constant
            max_number_of_antennas_station = params.number_of_strings_station * params.number_of_antennas_string;

        } // if idealized geometry
        #ifdef ARA_UTIL_EXISTS

        else { // non-idealized geometry

            AraGeomTool * araGeom = new AraGeomTool();
            cout << "read AraGeomTool" << endl;

            for (int i = 0; i < stations.size(); i++) {
                for (int j = 0; j < stations[i].strings.size(); j++) {

                    double avgX, avgY;

                    for (int k = 0; k < stations[i].strings[j].antennas.size(); k++) {

                        int chan = GetChannelfromStringAntenna(i + 1, j, k, settings1);

                        stations[i].strings[j].antennas[k].SetX(stations[i].GetX() + araGeom -> getStationInfo(i + 1, settings1->DETECTOR_YEAR) -> fAntInfo[chan - 1].antLocation[0]);
                        stations[i].strings[j].antennas[k].SetY(stations[i].GetY() + araGeom -> getStationInfo(i + 1, settings1->DETECTOR_YEAR) -> fAntInfo[chan - 1].antLocation[1]);
                        stations[i].strings[j].antennas[k].SetZ(araGeom -> getStationInfo(i + 1, settings1->DETECTOR_YEAR) -> fAntInfo[chan - 1].antLocation[2]);
                        cout << "DetectorStation:string:antenna:X:Y:Z:: " 
                             << i << " : " 
                             << j << " : " 
                             << k << " : "
                             << stations[i].strings[j].antennas[k].GetX() << " : " 
                             << stations[i].strings[j].antennas[k].GetY() << " : " 
                             << stations[i].strings[j].antennas[k].GetZ() << " : " 
                             << chan << " : " 
                             << endl;

                    }

                    //int chanstring = GetChannelfromStringAntenna (i+1, j,2);
                    int chanstring = GetChannelfromStringAntenna(i + 1, j, 2, settings1);

                    stations[i].strings[j].SetX(stations[i].GetX() + araGeom -> getStationInfo(i + 1, settings1->DETECTOR_YEAR) -> fAntInfo[chanstring - 1].antLocation[0]);
                    stations[i].strings[j].SetY(stations[i].GetY() + araGeom -> getStationInfo(i + 1, settings1->DETECTOR_YEAR) -> fAntInfo[chanstring - 1].antLocation[1]);

                }

                //
                // set antenna postions in borehole
                // and set type (h or v pol antenna) and set orientation (facing x or y)
                if (params.bore_hole_antenna_layout == 0 || params.bore_hole_antenna_layout == 1) {

                    for (int j = 0; j < stations[i].strings.size(); j++) {
                        for (int k = 0; k < stations[i].strings[j].antennas.size(); k++) {

                            if (k % 2 == 0) { 
                                stations[i].strings[j].antennas[k].type = 0; // v-pol
                            }
                            else {
                                stations[i].strings[j].antennas[k].type = 1; // h-pol
                            }

                            if (params.antenna_orientation == 0) {  // all borehole antennas facing same x
                                stations[i].strings[j].antennas[k].orient = 0;
                            }
                            else if (params.antenna_orientation == 1) { // borehole antennas one next facing different way
                                if (j == 0 || j == 3) {
                                    if (k == 0 || k == 1) { 
                                        stations[i].strings[j].antennas[k].orient = 0;
                                    }
                                    else { 
                                        stations[i].strings[j].antennas[k].orient = 1;
                                    }
                                } 
                                else {
                                    if (k == 0 || k == 1) {
                                        stations[i].strings[j].antennas[k].orient = 1;
                                    }
                                    else {
                                        stations[i].strings[j].antennas[k].orient = 0;
                                    }
                                }

                            } // end facing different. I know it only works with 4 strings, 4 antennas on each strings but couldn't find a better way than this. -Eugene
                        }
                    }

                } // end if bore hole antenna layout = 0 or 1 (where VHVH way but different numbers)
                else if (params.bore_hole_antenna_layout == 2) { // it's V-H-V-V

                    for (int j = 0; j < stations[i].strings.size(); j++) {
                        for (int k = 0; k < stations[i].strings[j].antennas.size(); k++) {

                            if (k == 1) {  // only the second antenna is H pol
                                stations[i].strings[j].antennas[k].type = 1; // h-pol
                            }
                            else { // other antennas are V pol
                                stations[i].strings[j].antennas[k].type = 0; // v-pol
                            }

                            if (params.antenna_orientation == 0) {  // all borehole antennas facing same x
                                stations[i].strings[j].antennas[k].orient = 0;
                            }
                            else if (params.antenna_orientation == 1) { // borehole antennas one next facing different way
                                if (j == 0 || j == 3) {
                                    if (k == 0 || k == 1) {
                                        stations[i].strings[j].antennas[k].orient = 0;
                                    }
                                    else {
                                        stations[i].strings[j].antennas[k].orient = 1;
                                    }
                                } 
                                else {
                                    if (k == 0 || k == 1) {
                                        stations[i].strings[j].antennas[k].orient = 1;
                                    }
                                    else {
                                        stations[i].strings[j].antennas[k].orient = 0;
                                    }
                                }

                            } // end facing different. I know it only works with 4 strings, 4 antennas on each strings but couldn't find a better way than this. -Eugene
                        }
                    }

                } // end if bore hole antenna layout = 2 (where VHVV way but different numbers)
                else if (params.bore_hole_antenna_layout == 3 || params.bore_hole_antenna_layout == 4) { // it's V-H-H-H or V-H-H

                    for (int j = 0; j < stations[i].strings.size(); j++) {
                        for (int k = 0; k < stations[i].strings[j].antennas.size(); k++) {

                            if (k == 0) { // only the first antenna is V pol
                                stations[i].strings[j].antennas[k].type = 0; // v-pol
                            }
                            else { // other antennas are H pol
                                stations[i].strings[j].antennas[k].type = 1; // h-pol
                            }

                            if (params.antenna_orientation == 0) {  // all borehole antennas facing same x
                                stations[i].strings[j].antennas[k].orient = 0;
                            }
                            else if (params.antenna_orientation == 1) { // borehole antennas one next facing different way
                                if (j == 0 || j == 3) {
                                    if (k == 0 || k == 1) {
                                        stations[i].strings[j].antennas[k].orient = 0;
                                    }
                                    else {
                                        stations[i].strings[j].antennas[k].orient = 1;
                                    }
                                } 
                                else {
                                    if (k == 0 || k == 1) { 
                                        stations[i].strings[j].antennas[k].orient = 1;
                                    }
                                    else { 
                                        stations[i].strings[j].antennas[k].orient = 0;
                                    }
                                }

                            } // end facing different. I know it only works with 4 strings, 4 antennas on each strings but couldn't find a better way than this. -Eugene
                        }
                    }

                } // end if bore hole antenna layout = 3 (where VHHH way)

                // set surface antenna postions
                stations[i].surfaces[0].SetX(stations[i].GetX() + (R_surface * cos(PI / 3.)));
                stations[i].surfaces[0].SetY(stations[i].GetY() + (R_surface * sin(PI / 3.)));

                stations[i].surfaces[1].SetX(stations[i].GetX() + (R_surface * cos(-PI / 3.)));
                stations[i].surfaces[1].SetY(stations[i].GetY() + (R_surface * sin(-PI / 3.)));

                stations[i].surfaces[2].SetX(stations[i].GetX() + (R_surface * cos(PI)));
                stations[i].surfaces[2].SetY(stations[i].GetY());

                stations[i].surfaces[3].SetX(stations[i].GetX());
                stations[i].surfaces[3].SetY(stations[i].GetY());

            } // end loop over stations i

            int antenna_count = 0;
            max_number_of_antennas_station = 0;
            // for non-idealized geometry, it's better to actually count number of stations
            for (int i = 0; i < (int)(stations.size()); i++) {

                antenna_count = 0;
                for (int j = 0; j < (int)(stations[i].strings.size()); j++) {
                    for (int k = 0; k < (int)(stations[i].strings[j].antennas.size()); k++) { 
                        antenna_count++;
                    }
                }
                stations[i].number_of_antennas = antenna_count;

                if (max_number_of_antennas_station < antenna_count) { 
                    max_number_of_antennas_station = antenna_count;
                }
            }

        } // if non-idealized geom
        #endif

        ReadAllAntennaGains(settings1);
        ReadAllAntennaImpedance(settings1);

        ReadNoiseFigure(string(getenv("ARA_SIM_DIR"))+"/data/ARA02_noiseFig.txt", settings1);

        // read filter file!!
        ReadFilter(string(getenv("ARA_SIM_DIR"))+"/data/filter.csv", settings1);
        // read preamp gain file!!
        ReadPreamp(string(getenv("ARA_SIM_DIR"))+"/data/preamp.csv", settings1);
        // read FOAM gain file!!
        ReadFOAM(string(getenv("ARA_SIM_DIR"))+"/data/FOAM.csv", settings1);
        // read gain offset for chs file!!
        ReadGainOffset_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/preamp_ch_gain_offset.csv", settings1); // only TestBed for now
        // read threshold offset for chs file!!
        ReadThresOffset_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/threshold_offset.csv", settings1); // only TestBed for now
        // read threshold values for chs file
        ReadThres_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/thresholds_TB.csv", settings1); // only TestBed for now
        
        // read system temperature for chs file!!
        cout << "check read testbed temp1" << endl;
        if (settings1 -> NOISE_CHANNEL_MODE != 0) { 
            ReadTemp_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/system_temperature.csv", settings1); // only TestBed for now
        }

        // read total elec. chain response file!!
        cout << "start read elect chain" << endl;
        if (settings1 -> CUSTOM_ELECTRONICS == 0) {
            //read the standard ARA electronics
            cout<<"     Reading standard ARA electronics response"<<endl;
            ReadElectChain(string(getenv("ARA_SIM_DIR"))+"/data/gain/ARA_Electronics_TotalGain_TwoFilters.csv", settings1);
          //ReadElectChain(string(getenv("ARA_SIM_DIR"))+"/data/gain/ARA_Electronics_TotalGainPhase.csv", settings1);
        }
        else if (settings1->CUSTOM_ELECTRONICS==1){
            //read a custom user defined electronics gain
            cout<<"     Reading custom electronics response"<<endl;
            ReadElectChain(string(getenv("ARA_SIM_DIR"))+"/data/gain/custom_electronics.csv", settings1);
        }
        cout << "done read elect chain" << endl;

        cout<<"     Reading standard trigger formation values"<<endl;
        ReadTrig_Delays_Masking(string(getenv("ARA_SIM_DIR"))+"/data/trigger/delays_masking_custom.csv", settings1);

    } // if mode == 1

    /////////////////////////////////////////////////////////////////////////////////    
    else if (mode == 2) {
        cout << "\n\tDector mode 2 : Pentagon" << endl;
        cout << "\n\tBy default, ARA-37 is set" << endl;
        ifstream ARA37(ARA37_file.c_str());
        cout << "We use " << ARA37_file.c_str() << " as antenna info." << endl;

        //
        // initialize info
        params.number_of_stations = 37;
        params.number_of_strings_station = 4; // ARA-1 has 4 strings
        params.number_of_antennas_string = 4; // 4 antennas on each strings
        params.number_of_surfaces_station = 4;

        params.core_x = 10000.; // all units are in meter
        params.core_y = 10000.;
        double R_string = 10.;
        double R_surface = 60.;
        double z_max = 200.;
        double z_btw = 10.;
        double z_btw_array[6]; // assume there will be less than 6 bore hole antennas at each string
        // these z_btw array will be used when settings->BH_ANT_SEP_DIST_ON=1 case
        for (int i = 0; i < 6; i++) {
            if (i == 0) { 
                z_btw_array[i] = 0.;
            }
            else if (i == 1) { 
                z_btw_array[i] = 2.;
            }
            else if (i == 2) { 
                z_btw_array[i] = 15.;
            }
            else if (i == 3) { 
                z_btw_array[i] = 2.;
            }
            else { 
                z_btw_array[i] = z_btw;
            }
        }
        double z_btw_total;
        params.stations_per_side = 4; // total 37 stations
        params.station_spacing = 2000.; // 2km spacing
        params.antenna_orientation = 0; // all antenna facing x
        params.bore_hole_antenna_layout = settings1 -> BORE_HOLE_ANTENNA_LAYOUT;
        // finish initialization

        // Read new parameters if there are...
        if (ARA37.is_open()) {
            while (ARA37.good()) {
                getline(ARA37, line);

                if (line[0] != "/" [0]) {
                    label = line.substr(0, line.find_first_of("="));

                    if (label == "core_x") {
                        params.core_x = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read core_x" << endl;
                    } 
                    else if (label == "core_y") {
                        params.core_y = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read core_y" << endl;
                    } 
                    else if (label == "R_string") {
                        R_string = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read R_string" << endl;
                    } 
                    else if (label == "R_surface") {
                        R_surface = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read R_surface" << endl;
                    } 
                    else if (label == "z_max") {
                        z_max = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read z_max" << endl;
                    } 
                    else if (label == "z_btw") {
                        z_btw = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read z_btw" << endl;
                    } 
                    else if (label == "z_btw01") {
                        z_btw_array[1] = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read z_btw bh ant0 and ant1" << endl;
                    } 
                    else if (label == "z_btw12") {
                        z_btw_array[2] = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read z_btw bh ant1 and ant2" << endl;
                    } 
                    else if (label == "z_btw23") {
                        z_btw_array[3] = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read z_btw bh ant2 and ant3" << endl;
                    } 
                    else if (label == "z_btw34") {
                        z_btw_array[4] = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read z_btw bh ant3 and ant4" << endl;
                    } 
                    else if (label == "z_btw45") {
                        z_btw_array[5] = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read z_btw bh ant4 and ant5" << endl;
                    } 
                    else if (label == "stations_per_side") {
                        params.stations_per_side = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read stations_per_side" << endl;
                    } 
                    else if (label == "station_spacing") {
                        params.station_spacing = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read station_spacting" << endl;
                    } 
                    else if (label == "antenna_orientation") {
                        params.antenna_orientation = atoi(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read antenna_orientation" << endl;
                    }
                }
            }
            ARA37.close();
        }
        // finished reading new parameters

        // set number of antennas in a string
        if (params.bore_hole_antenna_layout == 0) {  // VHVH layout
            params.number_of_antennas_string = 4;
        }
        else if (params.bore_hole_antenna_layout == 1) {  // VHV layout
            params.number_of_antennas_string = 3;
        }
        else if (params.bore_hole_antenna_layout == 2) {  // VHVV layout
            params.number_of_antennas_string = 4;
        }
        else if (params.bore_hole_antenna_layout == 3) {  // VHHH layout
            params.number_of_antennas_string = 4;
        }
        else if (params.bore_hole_antenna_layout == 4) {  // VHH layout
            params.number_of_antennas_string = 3;
        }

        // caculate number of stations, strings, antennas 
        params.number_of_stations = 1 + (3 * params.stations_per_side) * (params.stations_per_side - 1);

        params.number_of_strings = params.number_of_stations * params.number_of_strings_station;
        params.number_of_antennas = params.number_of_strings * params.number_of_antennas_string;

        // prepare vectors
        for (int i = 0; i < params.number_of_stations; i++) {
            stations.push_back(temp_station);

            for (int j = 0; j < params.number_of_surfaces_station; j++) { 
                stations[i].surfaces.push_back(temp_surface);
            }

            for (int k = 0; k < params.number_of_strings_station; k++) {
                stations[i].strings.push_back(temp_string);

                for (int l = 0; l < params.number_of_antennas_string; l++) { 
                    stations[i].strings[k].antennas.push_back(temp_antenna);
                }
            }

        }
        // end prepare vectors

        // for ARA-37 (or more than 1 station case), need code for setting position for all 37 stations here!
        // here, this only works for pentagon shape!
        double y_offset = (double) params.station_spacing * sqrt(3) / 2.;

        int station_count = 0;

        for (int irow = 0; irow < ((int) params.stations_per_side * 2) - 1; irow++) {
            double current_y = y_offset * ((double) params.stations_per_side - 1 - irow) + params.core_y;
            int stations_this_row = (2 * (int) params.stations_per_side - 1) - abs((int) params.stations_per_side - 1 - irow);

            for (int istation = 0; istation < stations_this_row; istation++) {
                if (station_count < stations.size()) {
                    stations[station_count].SetY(current_y);
                    stations[station_count].SetX((double) params.station_spacing * ((double) istation - ((double) stations_this_row - 1.) / 2.) + params.core_x);
                    station_count++;
                } 
                else {
                    cout << "\n\tError, too many stations !" << endl;
                }
            }
        }
        // finished setting all stations' position

        cout << "total station_count : " << station_count << endl;
        if (station_count != (int) params.number_of_stations) { 
            cout << "\n\tError, the number of stations initialized doesn't match the number requested!" << endl;
        }

        // set antenna values from parameters
        // set station positions
        for (int i = 0; i < stations.size(); i++) {

            // set string postions based on station position
            stations[i].strings[0].SetX(stations[i].GetX() - (R_string * cos(PI / 4.)));
            stations[i].strings[0].SetY(stations[i].GetY() + (R_string * sin(PI / 4.)));

            stations[i].strings[1].SetX(stations[i].GetX() + (R_string * cos(PI / 4.)));
            stations[i].strings[1].SetY(stations[i].GetY() + (R_string * sin(PI / 4.)));

            stations[i].strings[2].SetX(stations[i].GetX() - (R_string * cos(PI / 4.)));
            stations[i].strings[2].SetY(stations[i].GetY() - (R_string * sin(PI / 4.)));

            stations[i].strings[3].SetX(stations[i].GetX() + (R_string * cos(PI / 4.)));
            stations[i].strings[3].SetY(stations[i].GetY() - (R_string * sin(PI / 4.)));

            // set antenna postions in borehole
            // and set type (h or v pol antenna) and set orientation (facing x or y)
            if (params.bore_hole_antenna_layout == 0 || params.bore_hole_antenna_layout == 1) {
                for (int j = 0; j < stations[i].strings.size(); j++) {
                    for (int k = 0; k < stations[i].strings[j].antennas.size(); k++) {

                        if (settings1 -> BH_ANT_SEP_DIST_ON == 0) {
                            stations[i].strings[j].antennas[k].SetZ(-z_max + z_btw * k);
                        }
                        else if (settings1 -> BH_ANT_SEP_DIST_ON == 1) {
                            z_btw_total = 0.;
                            for (int l = 0; l < k + 1; l++) {
                                z_btw_total += z_btw_array[l];
                            }
                            
                            stations[i].strings[j].antennas[k].SetZ(-z_max + z_btw_total);
                        }

                        if (k % 2 == 0) {
                            stations[i].strings[j].antennas[k].type = 0; // v-pol
                        }
                        else {
                            stations[i].strings[j].antennas[k].type = 1; // h-pol
                        }

                        if (params.antenna_orientation == 0) {  // all borehole antennas facing same x
                            stations[i].strings[j].antennas[k].orient = 0;
                        }
                        else if (params.antenna_orientation == 1) { // borehole antennas one next facing different way
                            if (j == 0 || j == 3) {
                                if (k == 0 || k == 1) { 
                                    stations[i].strings[j].antennas[k].orient = 0;
                                }
                                else { 
                                    stations[i].strings[j].antennas[k].orient = 1;
                                }
                            }
                            else {
                                if (k == 0 || k == 1) { 
                                    stations[i].strings[j].antennas[k].orient = 1;
                                }
                                else { 
                                    stations[i].strings[j].antennas[k].orient = 0;
                                }
                            }

                        } // end facing different. I know it only works with 4 strings, 4 antennas on each strings but couldn't find a better way than this. -Eugene
                    }
                }
            } // end if bore hole antenna layout = 0 or 1 (where VHVH way but different numbers)
            else if (params.bore_hole_antenna_layout == 2) { // it's V-H-V-V
                for (int j = 0; j < stations[i].strings.size(); j++) {
                    for (int k = 0; k < stations[i].strings[j].antennas.size(); k++) {

                        if (settings1 -> BH_ANT_SEP_DIST_ON == 0) {
                            stations[i].strings[j].antennas[k].SetZ(-z_max + z_btw * k);
                        }
                        else if (settings1 -> BH_ANT_SEP_DIST_ON == 1) {
                            z_btw_total = 0.;
                            for (int l = 0; l < k + 1; l++) 
                                z_btw_total += z_btw_array[l];
                            
                            stations[i].strings[j].antennas[k].SetZ(-z_max + z_btw_total);
                        }

                        if (k == 1) {  // only the second antenna is H pol
                            stations[i].strings[j].antennas[k].type = 1; // h-pol
                        }
                        else {  // other antennas are V pol
                            stations[i].strings[j].antennas[k].type = 0; // v-pol
                        }

                        if (params.antenna_orientation == 0) {  // all borehole antennas facing same x
                            stations[i].strings[j].antennas[k].orient = 0;
                        }
                        else if (params.antenna_orientation == 1) { // borehole antennas one next facing different way
                            if (j == 0 || j == 3) {
                                if (k == 0 || k == 1) { 
                                    stations[i].strings[j].antennas[k].orient = 0;
                                }
                                else {
                                    stations[i].strings[j].antennas[k].orient = 1;
                                }
                            }
                            else {
                                if (k == 0 || k == 1) { 
                                    stations[i].strings[j].antennas[k].orient = 1;
                                }
                                else {
                                    stations[i].strings[j].antennas[k].orient = 0;
                                }
                            }

                        } // end facing different. I know it only works with 4 strings, 4 antennas on each strings but couldn't find a better way than this. -Eugene
                    }
                }
            } // end if bore hole antenna layout = 0 or 1 (where VHVH way but different numbers)
            else if (params.bore_hole_antenna_layout == 3 || params.bore_hole_antenna_layout == 4) { // it's V-H-H-H or V-H-H
                for (int j = 0; j < stations[i].strings.size(); j++) {
                    for (int k = 0; k < stations[i].strings[j].antennas.size(); k++) {

                        if (settings1 -> BH_ANT_SEP_DIST_ON == 0) {
                            stations[i].strings[j].antennas[k].SetZ(-z_max + z_btw * k);
                        }
                        else if (settings1 -> BH_ANT_SEP_DIST_ON == 1) {
                            z_btw_total = 0.;
                            for (int l = 0; l < k + 1; l++) { 
                                z_btw_total += z_btw_array[l];
                            }
                            
                            stations[i].strings[j].antennas[k].SetZ(-z_max + z_btw_total);
                        }

                        if (k == 0) {  // only the first antenna is V pol
                            stations[i].strings[j].antennas[k].type = 0; // v-pol
                        }
                        else {  // other antennas are H pol
                            stations[i].strings[j].antennas[k].type = 1; // h-pol
                        }

                        if (params.antenna_orientation == 0) {  // all borehole antennas facing same x
                            stations[i].strings[j].antennas[k].orient = 0;
                        }
                        else if (params.antenna_orientation == 1) { // borehole antennas one next facing different way
                            if (j == 0 || j == 3) {
                                if (k == 0 || k == 1) { 
                                    stations[i].strings[j].antennas[k].orient = 0;
                                }
                                else { 
                                    stations[i].strings[j].antennas[k].orient = 1;
                                }
                            } 
                            else {
                                if (k == 0 || k == 1) { 
                                    stations[i].strings[j].antennas[k].orient = 1;
                                }
                                else { 
                                    stations[i].strings[j].antennas[k].orient = 0;
                                }
                            }

                        } // end facing different. I know it only works with 4 strings, 4 antennas on each strings but couldn't find a better way than this. -Eugene
                    }
                }
            } // end if bore hole antenna layout = 3 (where VHHH way)

            // set surface antenna postions
            stations[i].surfaces[0].SetX(stations[i].GetX() + (R_surface * cos(PI / 3.)));
            stations[i].surfaces[0].SetY(stations[i].GetY() + (R_surface * sin(PI / 3.)));

            stations[i].surfaces[1].SetX(stations[i].GetX() + (R_surface * cos(-PI / 3.)));
            stations[i].surfaces[1].SetY(stations[i].GetY() + (R_surface * sin(-PI / 3.)));

            stations[i].surfaces[2].SetX(stations[i].GetX() + (R_surface * cos(PI)));
            stations[i].surfaces[2].SetY(stations[i].GetY());

            stations[i].surfaces[3].SetX(stations[i].GetX());
            stations[i].surfaces[3].SetY(stations[i].GetY());

            stations[i].number_of_antennas = params.number_of_strings_station * params.number_of_antennas_string;

        } // loop over stations i

        // for idealized geometry, number of antennas in a station is constant
        max_number_of_antennas_station = params.number_of_strings_station * params.number_of_antennas_string;

        ReadAllAntennaGains(settings1);
        ReadAllAntennaImpedance(settings1);

        ReadNoiseFigure(string(getenv("ARA_SIM_DIR"))+"/data/ARA02_noiseFig.txt", settings1);

        ReadFilter(string(getenv("ARA_SIM_DIR"))+"/data/filter.csv", settings1);
        // read preamp gain file!!
        ReadPreamp(string(getenv("ARA_SIM_DIR"))+"/data/preamp.csv", settings1);
        // read FOAM gain file!!
        ReadFOAM(string(getenv("ARA_SIM_DIR"))+"/data/FOAM.csv", settings1);
        // read gain offset for chs file!!
        ReadGainOffset_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/preamp_ch_gain_offset.csv", settings1); // only TestBed for now
        // read threshold offset for chs file!!
        ReadThresOffset_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/threshold_offset.csv", settings1); // only TestBed for now
        // read threshold values for chs file
        ReadThres_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/thresholds_TB.csv", settings1); // only TestBed for now
        // read system temperature for chs file!!

        cout << "check read temp testbed 2" << endl;
        if (settings1 -> NOISE_CHANNEL_MODE != 0) {
            ReadTemp_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/system_temperature.csv", settings1); // only TestBed for now
        }
        // read total elec. chain response file!!
        cout << "start read elect chain" << endl;
        if (settings1 -> CUSTOM_ELECTRONICS == 0) {
            //read the standard ARA electronics
            cout<<"     Reading standard ARA electronics response"<<endl;
            ReadElectChain(string(getenv("ARA_SIM_DIR"))+"/data/gain/ARA_Electronics_TotalGain_TwoFilters.csv", settings1); //Originally it was the TwoFilters
            //ReadElectChain(string(getenv("ARA_SIM_DIR"))+"/data/gain/ARA_Electronics_TotalGainPhase.csv", settings1);
        }
        else if (settings1->CUSTOM_ELECTRONICS==1){
            //read a custom user defined electronics gain
            cout<<"     Reading custom electronics response"<<endl;
            ReadElectChain(string(getenv("ARA_SIM_DIR"))+"/data/gain/custom_electronics.csv", settings1);
        }

        cout<<"     Reading standard trigger formation values"<<endl;
        ReadTrig_Delays_Masking(string(getenv("ARA_SIM_DIR"))+"/data/trigger/delays_masking_custom.csv", settings1);

    } // if mode == 2

    /////////////////////////////////////////////////////////////////////////////////    
    else if (mode == 3) {

        // initialize info
        params.number_of_stations = 1; //including Testbed
        params.number_of_strings_station = 4; // ARA-1 has 4 strings
        params.number_of_antennas_string = 4; // 4 antennas on each strings
        params.number_of_surfaces_station = 4;
        params.number_of_channels = 20;

        params.core_x = 10000.;
        params.core_y = 10000.;
        double R_string = 10.; // all units are in meter
        double R_surface = 60.;
        double z_max = 200.;
        double z_btw = 20.;
        params.stations_per_side = 4; // total 37 stations
        params.station_spacing = 2000.; // 2km spacing for borehole stations
        params.antenna_orientation = 0; // all antenna facing x
        params.bore_hole_antenna_layout = settings1 -> BORE_HOLE_ANTENNA_LAYOUT;
        // finish initialization
        //

        // mode == 3 currently just use installed TestBed station geom information.
        // So don't need to read any more information

        // Read new parameters if there are...
        ifstream ARA_N(ARA_N_file.c_str());
        if (ARA_N.is_open()) {
            while (ARA_N.good()) {
                getline(ARA_N, line);

                if (line[0] != "/" [0]) {
                    label = line.substr(0, line.find_first_of("="));

                    if (label == "core_x") {
                        params.core_x = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read core_x" << endl;
                    } 
                    else if (label == "core_y") {
                        params.core_y = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read core_y" << endl;
                    } 
                    else if (label == "R_string") {
                        R_string = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read R_string" << endl;
                    } 
                    else if (label == "R_surface") {
                        R_surface = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read R_surface" << endl;
                    } 
                    else if (label == "z_max") {
                        z_max = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read z_max" << endl;
                    } 
                    else if (label == "z_btw") {
                        z_btw = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read z_btw" << endl;
                    } 
                    else if (label == "number_of_stations") {
                        params.number_of_stations = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read stations_per_side" << endl;
                    } 
                    else if (label == "station_spacing") {
                        params.station_spacing = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read station_spacting" << endl;
                    } 
                    else if (label == "antenna_orientation") {
                        params.antenna_orientation = atoi(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read antenna_orientation" << endl;
                    }
                }
            }
            ARA_N.close();
        }
        // finished reading new parameters

        params.number_of_antennas_string = 4;

        // prepare vectors
        PrepareVectorsInstalled();
        // end prepare vectors

        // for ARA-37 (or more than 1 station case), need code for setting position for all 37 stations here!
        int station_count = 0;

        for (int istation = 0; istation < (int) params.number_of_stations; istation++) {
            if (station_count < (int) params.number_of_stations - 1) {
                stations[station_count].SetX(params.core_x + (double) params.station_spacing * cos((PI / 3.) * (double) station_count));
                stations[station_count].SetY(params.core_y + (double) params.station_spacing * sin((PI / 3.) * (double) station_count));
                station_count++;
            } 
            else if (station_count < (int) params.number_of_stations) {
                stations[station_count].SetX(params.core_x);
                stations[station_count].SetY(params.core_y);
                station_count++;
            } 
            else 
                cout << "\n\tError, too many stations !" << endl;
        }
        // finished setting all stations' position

        if (station_count != (int) params.number_of_stations) { 
            cout << "\n\tError, station number not match !" << endl;
        }

        // set antenna values from parameters
        // set station positions
        #ifdef ARA_UTIL_EXISTS
        UseAntennaInfo(0, settings1);
        #endif
        for (int i = 0; i < stations.size(); i++) {
            stations[i].StationID = i;
            
            if (settings1 -> USE_INSTALLED_TRIGGER_SETTINGS == 0) {
                stations[i].NFOUR = 1024;
                stations[i].TIMESTEP = 1. / 2.6 * 1.E-9;
                stations[i].TRIG_WINDOW = 2.5E-7;
                stations[i].DATA_BIN_SIZE = settings1 -> DATA_BIN_SIZE;
            } 
            else if (settings1 -> USE_INSTALLED_TRIGGER_SETTINGS == 1) {
                if (stations[i].StationID == 0) {
                    stations[i].NFOUR = 1024;
                    stations[i].TIMESTEP = 1. / 2.6 * 1.E-9;
                    stations[i].TRIG_WINDOW = 2.5E-7;
                    stations[i].DATA_BIN_SIZE = settings1 -> DATA_BIN_SIZE;
                }
                else if (stations[i].StationID == 1) {
                    stations[i].NFOUR = 1024;
                    stations[i].TIMESTEP = 1. / 2.6 * 1.E-9;
                    stations[i].TRIG_WINDOW = 2.5E-7;
                    stations[i].DATA_BIN_SIZE = settings1 -> DATA_BIN_SIZE;
                }
            }
        }

        params.number_of_antennas = 0;

        cout << "DETECTOR=3 TB station geom info" << endl;

        for (int j = 0; j < stations[0].strings.size(); j++) {
            for (int k = 0; k < stations[0].strings[j].antennas.size(); k++) {

                cout << "DetectorStation2:string:antenna:X:Y:Z:chno :: " 
                     << j << " : " 
                     << k << " : " 
                     << stations[0].strings[j].antennas[k].GetX() << " : " 
                     << stations[0].strings[j].antennas[k].GetY() << " : " 
                     << stations[0].strings[j].antennas[k].GetZ() << " : \t" 
                     << GetChannelfromStringAntenna(0, j, k, settings1) 
                     << endl;

                params.number_of_antennas++;
            }
        }

        cout << "after FlattoEarth, station0 location" << endl;
        for (int j = 0; j < stations[0].strings.size(); j++) {
            for (int k = 0; k < stations[0].strings[j].antennas.size(); k++) {

                cout << "Detector:station:string:antenna:X:Y:Z:R:Theta:Phi:: " 
                     << "0" << " : " 
                     << j << " : " 
                     << k << " : " 
                     << stations[0].strings[j].antennas[k].GetX() << " : " 
                     << stations[0].strings[j].antennas[k].GetY() << " : " 
                     << stations[0].strings[j].antennas[k].GetZ() << " : " 
                     << stations[0].strings[j].antennas[k].R() << " : " 
                     << stations[0].strings[j].antennas[k].Theta() << " : " 
                     << stations[0].strings[j].antennas[k].Phi() << " : " 
                     << icesurface -> Surface(stations[0].strings[j].antennas[k].Lon(), stations[0].strings[j].antennas[k].Lat()) << " : " 
                     << endl;
            }
        }

        int antenna_count = 0;
        max_number_of_antennas_station = 0;
        // for non-idealized geometry, it's better to actually count number of stations
        for (int i = 0; i < (int)(stations.size()); i++) {

            antenna_count = 0;
            for (int j = 0; j < (int)(stations[i].strings.size()); j++) {
                for (int k = 0; k < (int)(stations[i].strings[j].antennas.size()); k++) { 
                    antenna_count++;
                }
            }
            stations[i].number_of_antennas = antenna_count;

            if (max_number_of_antennas_station < antenna_count) { 
                max_number_of_antennas_station = antenna_count;
            }
        }

        ReadAllAntennaGains(settings1);
        ReadAllAntennaImpedance(settings1);

        ReadNoiseFigure(string(getenv("ARA_SIM_DIR"))+"/data/ARA02_noiseFig.txt", settings1);

        // read filter file!!
        ReadFilter(string(getenv("ARA_SIM_DIR"))+"/data/filter.csv", settings1);
        // read preamp gain file!!
        ReadPreamp(string(getenv("ARA_SIM_DIR"))+"/data/preamp.csv", settings1);
        // read FOAM gain file!!
        ReadFOAM(string(getenv("ARA_SIM_DIR"))+"/data/FOAM.csv", settings1);

        // read Rayleigh fit for freq range, bh channels
        if (settings1 -> NOISE == 1) { 
            ReadRayleighFit_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/RayleighFit_TB.csv", settings1); // read and save RFCM gain
        }

        // read RFCM gain file!! (measured value in ICL)
        if (settings1 -> USE_TESTBED_RFCM_ON == 1) {
            ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R1C1.csv", settings1); // read and save RFCM gain for ch1
            ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R1C2.csv", settings1); // read and save RFCM gain for ch2
            ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R1C3.csv", settings1); // read and save RFCM gain for ch3
            ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R1C4.csv", settings1); // read and save RFCM gain for ch4
            ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R2C5.csv", settings1); // read and save RFCM gain for ch5
            ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R2C6.csv", settings1); // read and save RFCM gain for ch6
            ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R2C7.csv", settings1); // read and save RFCM gain for ch7
            ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R2C8.csv", settings1); // read and save RFCM gain for ch8
            ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R3C9.csv", settings1); // read and save RFCM gain for ch9
            ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R3C10.csv", settings1); // read and save RFCM gain for ch10
            ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R3C11.csv", settings1); // read and save RFCM gain for ch11
            ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R3C12.csv", settings1); // read and save RFCM gain for ch12
            ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R4C13.csv", settings1); // read and save RFCM gain for ch13
            ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R4C14.csv", settings1); // read and save RFCM gain for ch14
            ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R4C15.csv", settings1); // read and save RFCM gain for ch15
            ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R4C16.csv", settings1); // read and save RFCM gain for ch16
        }

        // read gain offset for chs file!!
        ReadGainOffset_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/preamp_ch_gain_offset.csv", settings1); // only TestBed for now
        // read threshold offset for chs file!!
        ReadThresOffset_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/threshold_offset.csv", settings1); // only TestBed for now
        // read threshold values for chs file
        ReadThres_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/thresholds_TB.csv", settings1); // only TestBed for now
        
        // read system temperature for chs file!!
        cout << "check read temp testbed 3" << endl;
        if (settings1 -> NOISE_CHANNEL_MODE != 0) { 
            ReadTemp_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/system_temperature.csv", settings1); // only TestBed for now
        }

        // read total elec. chain response file!!
        cout << "start read elect chain" << endl;
        if (settings1 -> CUSTOM_ELECTRONICS == 0) {
            //read the standard ARA electronics
            cout<<"     Reading standard ARA electronics response"<<endl;
            ReadElectChain(string(getenv("ARA_SIM_DIR"))+"/data/gain/ARA_Electronics_TotalGain_TwoFilters.csv", settings1); //Originally it was the TwoFilters
            //ReadElectChain(string(getenv("ARA_SIM_DIR"))+"/data/gain/ARA_Electronics_TotalGainPhase.csv", settings1);
        }
        else if (settings1->CUSTOM_ELECTRONICS==1){
            //read a custom user defined electronics gain
            cout<<"     Reading custom electronics response"<<endl;
            ReadElectChain(string(getenv("ARA_SIM_DIR"))+"/data/gain/custom_electronics.csv", settings1);
        }
        cout << "done read elect chain" << endl;

        // if calpulser case
        if (settings1 -> CALPULSER_ON > 0) { 
            // read TestBed Calpulser waveform measured (before pulser)
            ReadCalPulserWF(string(getenv("ARA_SIM_DIR"))+"/data/CalPulserWF.txt", settings1);
        }

        cout<<"     Reading standard trigger formation values"<<endl;
        ReadTrig_Delays_Masking(string(getenv("ARA_SIM_DIR"))+"/data/trigger/delays_masking_custom.csv", settings1);

    } // if mode == 3
    
    else if (mode == 4) {

        // initialize info
        params.number_of_stations = 1; //including Testbed
        params.number_of_strings_station = 4; // ARA-1 has 4 strings
        params.number_of_antennas_string = 4; // 4 antennas on each strings
        params.number_of_surfaces_station = 4;
        params.number_of_channels = 20;

        params.core_x = 10000.;
        params.core_y = 10000.;
        double R_string = 10.; // all units are in meter
        double R_surface = 60.;
        double z_max = 200.;
        double z_btw = 20.;
        params.stations_per_side = 4; // total 37 stations
        params.station_spacing = 2000.; // 2km spacing for borehole stations
        params.antenna_orientation = 0; // all antenna facing x
        params.bore_hole_antenna_layout = settings1 -> BORE_HOLE_ANTENNA_LAYOUT;
        // finish initialization

        // Read new parameters if there are...
        ifstream ARA_N(ARA_N_file.c_str());
        if (ARA_N.is_open()) {
            while (ARA_N.good()) {
                getline(ARA_N, line);

                if (line[0] != "/" [0]) {
                    label = line.substr(0, line.find_first_of("="));

                    if (label == "core_x") {
                        params.core_x = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read core_x" << endl;
                    } 
                    else if (label == "core_y") {
                        params.core_y = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read core_y" << endl;
                    } 
                    else if (label == "R_string") {
                        R_string = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read R_string" << endl;
                    } 
                    else if (label == "R_surface") {
                        R_surface = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read R_surface" << endl;
                    } 
                    else if (label == "z_max") {
                        z_max = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read z_max" << endl;
                    } 
                    else if (label == "z_btw") {
                        z_btw = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read z_btw" << endl;
                    } 
                    else if (label == "number_of_stations") {
                        params.number_of_stations = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read stations_per_side" << endl;
                    } 
                    else if (label == "station_spacing") {
                        params.station_spacing = atof(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read station_spacting" << endl;
                    } 
                    else if (label == "antenna_orientation") {
                        params.antenna_orientation = atoi(line.substr(line.find_first_of("=") + 1).c_str());
                        cout << "read antenna_orientation" << endl;
                    }
                }
            }
            ARA_N.close();
        }
        // finished reading new parameters

        params.number_of_antennas_string = 4;

        PrepareVectorsInstalled(settings1 -> DETECTOR_STATION);

        int station_count = 0;

        stations[0].SetX(params.core_x);
        stations[0].SetY(params.core_y);

        if (station_count != (int) params.number_of_stations) { 
            cout << "\n\tError, station number not match !" << endl;
        }


        #ifdef ARA_UTIL_EXISTS
        ImportStationInfo(settings1, 0, settings1 -> DETECTOR_STATION);
        #endif

        std::cout << "Imported Station info" << std::endl;

        int stationID = settings1 -> DETECTOR_STATION;


        for (int i = 0; i < (int) stations.size(); i++) {
            stations[i].StationID = settings1 -> DETECTOR_STATION;
            if (settings1 -> USE_INSTALLED_TRIGGER_SETTINGS == 0) {
                stations[i].NFOUR = 1024;
                stations[i].TIMESTEP = 1. / 2.6 * 1.E-9;
                stations[i].TRIG_WINDOW = 2.5E-7;
                stations[i].DATA_BIN_SIZE = settings1 -> DATA_BIN_SIZE;
            } 
            else if (settings1 -> USE_INSTALLED_TRIGGER_SETTINGS == 1) {
                if (stations[i].StationID == 0) {
                    stations[i].NFOUR = 1024;
                    stations[i].TIMESTEP = 1. / 2.6 * 1.E-9;
                    stations[i].TRIG_WINDOW = 2.5E-7;
                    stations[i].DATA_BIN_SIZE = settings1 -> DATA_BIN_SIZE;
                }
                else if (stations[i].StationID == 1) {
                    stations[i].NFOUR = 1024;
                    stations[i].TIMESTEP = 1. / 2.6 * 1.E-9;
                    stations[i].TRIG_WINDOW = 2.5E-7;
                    stations[i].DATA_BIN_SIZE = settings1 -> DATA_BIN_SIZE;
                }
            }
        }

        params.number_of_antennas = 0;

        cout << "DETECTOR=4 imported station geom info" << endl;

        for (int j = 0; j < stations[0].strings.size(); j++) {
            for (int k = 0; k < stations[0].strings[j].antennas.size(); k++) {

                cout << "DetectorStation2:string:antenna:X:Y:Z:chno :: " 
                     << j << " : " 
                     << k << " : " 
                     << stations[0].strings[j].antennas[k].GetX() << " : " 
                     << stations[0].strings[j].antennas[k].GetY() << " : " 
                     << stations[0].strings[j].antennas[k].GetZ() << " : \t" 
                     << GetChannelfromStringAntenna(0, j, k, settings1) 
                     << endl;

                params.number_of_antennas++;
            }
        }

        cout << "after FlattoEarth, station0 location" << endl;
        for (int j = 0; j < stations[0].strings.size(); j++) {
            for (int k = 0; k < stations[0].strings[j].antennas.size(); k++) {

                cout << "Detector:station:string:antenna:X:Y:Z:R:Theta:Phi:: " 
                     << "0" << " : " 
                     << j << " : " 
                     << k << " : " 
                     << stations[0].strings[j].antennas[k].GetX() << " : " 
                     << stations[0].strings[j].antennas[k].GetY() << " : " 
                     << stations[0].strings[j].antennas[k].GetZ() << " : " 
                     << stations[0].strings[j].antennas[k].R() << " : " 
                     << stations[0].strings[j].antennas[k].Theta() << " : " 
                     << stations[0].strings[j].antennas[k].Phi() << " : " 
                     << icesurface -> Surface(stations[0].strings[j].antennas[k].Lon(), stations[0].strings[j].antennas[k].Lat()) << " : " 
                     << endl;
            }
        }

        int antenna_count = 0;
        max_number_of_antennas_station = 0;
        // for non-idealized geometry, it's better to actually count number of stations
        for (int i = 0; i < (int)(stations.size()); i++) {

            antenna_count = 0;
            for (int j = 0; j < (int)(stations[i].strings.size()); j++) {
                for (int k = 0; k < (int)(stations[i].strings[j].antennas.size()); k++) { 
                    antenna_count++;
                }
            }
            stations[i].number_of_antennas = antenna_count;

            if (max_number_of_antennas_station < antenna_count) { 
                max_number_of_antennas_station = antenna_count;
            }
        }

        ReadAllAntennaGains(settings1);
        ReadAllAntennaImpedance(settings1);

        //Read the noise figures
        ReadNoiseFigure(string(getenv("ARA_SIM_DIR"))+"/data/ARA02_noiseFig.txt", settings1);

        // read filter file!!
        ReadFilter(string(getenv("ARA_SIM_DIR"))+"/data/filter.csv", settings1);
        // read preamp gain file!!
        ReadPreamp(string(getenv("ARA_SIM_DIR"))+"/data/preamp.csv", settings1);
        // read FOAM gain file!!
        ReadFOAM(string(getenv("ARA_SIM_DIR"))+"/data/FOAM.csv", settings1);

        if (settings1 -> NOISE_CHANNEL_MODE != 0) 
            ReadTemp_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/system_temperature.csv", settings1); // only TestBed for now

        if (settings1 -> DETECTOR_STATION == 0) {
            // read Rayleigh fit for freq range, bh channels
            if (settings1 -> NOISE == 1) { 
                ReadRayleighFit_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/RayleighFit_TB.csv", settings1); // read and save RFCM gain
            }

            // read RFCM gain file!! (measured value in ICL)
            if (settings1 -> USE_TESTBED_RFCM_ON == 1) {
                ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R1C1.csv", settings1); // read and save RFCM gain for ch1
                ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R1C2.csv", settings1); // read and save RFCM gain for ch2
                ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R1C3.csv", settings1); // read and save RFCM gain for ch3
                ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R1C4.csv", settings1); // read and save RFCM gain for ch4
                ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R2C5.csv", settings1); // read and save RFCM gain for ch5
                ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R2C6.csv", settings1); // read and save RFCM gain for ch6
                ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R2C7.csv", settings1); // read and save RFCM gain for ch7
                ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R2C8.csv", settings1); // read and save RFCM gain for ch8
                ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R3C9.csv", settings1); // read and save RFCM gain for ch9
                ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R3C10.csv", settings1); // read and save RFCM gain for ch10
                ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R3C11.csv", settings1); // read and save RFCM gain for ch11
                ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R3C12.csv", settings1); // read and save RFCM gain for ch12
                ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R4C13.csv", settings1); // read and save RFCM gain for ch13
                ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R4C14.csv", settings1); // read and save RFCM gain for ch14
                ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R4C15.csv", settings1); // read and save RFCM gain for ch15
                ReadRFCM_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/TestBed_RFCM/R4C16.csv", settings1); // read and save RFCM gain for ch16
            }

            // read gain offset for chs file!!
            ReadGainOffset_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/preamp_ch_gain_offset.csv", settings1); // only TestBed for now
            // read threshold offset for chs file!!
            ReadThresOffset_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/threshold_offset.csv", settings1); // only TestBed for now
            // read threshold values for chs file
            ReadThres_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/thresholds_TB.csv", settings1); // only TestBed for now

            // read system temperature for chs file!!
            cout << "check read temp testbed 4" << endl;
            if (settings1 -> NOISE_CHANNEL_MODE != 0) { 
                ReadTemp_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/system_temperature.csv", settings1); // only TestBed for now
            }
        }
        if (settings1 -> DETECTOR_STATION > 0) {
            // simulating a deep station (not testbed, DETECTOR_STATION==0)

            // if simuating detector specific noise, need to load those files

            if(settings1->NOISE==1){
                cout <<"Reading in situ ARA noise for this station and configuration from file: " <<endl;
                char the_rayleigh_filename[500];
                sprintf(the_rayleigh_filename, "noise/sigmavsfreq_A_%d_config_%d.csv",
                    settings1->DETECTOR_STATION,  settings1->DETECTOR_STATION_LIVETIME_CONFIG);
                sprintf(the_rayleigh_filename, "%s", StationDataFile(the_rayleigh_filename, settings1->REPLICATE_2024_STATION_DATA > 0).c_str());
                cout << the_rayleigh_filename << endl;
                ReadRayleighFit_DeepStation(std::string(the_rayleigh_filename), settings1);
            }
        }

        // read total elec. chain response file!!
        cout << "start read elect chain" << endl;
        if (settings1 -> CUSTOM_ELECTRONICS == 0) {
            //read the standard ARA electronics
            if(settings1->DETECTOR_STATION > 0){
                char the_gain_filename[500];
                // REPLICATE_2024_ELECT_PHASE: 2024 AraSim kept the in-situ file's phase also with consistency on
                const bool insitu_phase_2024 = settings1->REPLICATE_2024_ELECT_PHASE > 0 && settings1->DETECTOR_STATION_LIVETIME_CONFIG != -1;
                if((settings1->DETECTOR_STATION_LIVETIME_CONFIG == -1 || settings1->ELECTRONICS_ANTENNA_CONSISTENCY==1) && !insitu_phase_2024) {
                    sprintf(the_gain_filename, "%s/data/gain/ARA_Electronics_TotalGain_TwoFilters.csv", getenv("ARA_SIM_DIR"));
                    cout<<" Reading standard ARA electronics response from file:"<<endl;
                    cout << the_gain_filename <<endl;
                }
                else {
                    cout <<" Reading in situ ARA electronics response for this station and configuration from file:"<<endl;	
                    sprintf(the_gain_filename, "gain/In_situ_Electronics_A%d_C%d.csv",
                                               settings1->DETECTOR_STATION,  settings1->DETECTOR_STATION_LIVETIME_CONFIG);
                    sprintf(the_gain_filename, "%s", StationDataFile(the_gain_filename, settings1->REPLICATE_2024_STATION_DATA > 0).c_str());
                    cout << the_gain_filename << endl;
                }  
                
                ReadElectChain(std::string(the_gain_filename), settings1);
                if(settings1->ELECTRONICS_ANTENNA_CONSISTENCY==1) {
                    if(settings1->NOISE==1) {
                        cout << " Recalculating in situ electronic response amplitude to ensure consistency with antenna model used here." << endl;
                        ReadAmplifierNoiseFigure(settings1); // load amplifier noise figure
                        CalculateElectChain(settings1); // calculate consistent electronics chain gain amplitude
                    }
                    else {
                        cerr << "WARNING - Antenna model used to calculate in situ gain model may not match that used in this simulation!" << endl;
                        cerr << "\t To ensure consistency load an in-situ noise model with NOISE = 1." << endl;
                    } 
                }
            }
            else{ // testbed only
              cout <<"    In situ gain model does not exist for this station"<<endl;
              ReadElectChain(string(getenv("ARA_SIM_DIR"))+"/data/gain/ARA_Electronics_TotalGain_TwoFilters.csv", settings1);
            }
        }
        else if (settings1->CUSTOM_ELECTRONICS==1){
            //read a custom user defined electronics gain
            cout<<"     Reading custom electronics response"<<endl;
            ReadElectChain(string(getenv("ARA_SIM_DIR"))+"/data/gain/custom_electronics.csv", settings1);
        }
        cout << "done read elect chain" << endl;

        // if calpulser case
        if (settings1 -> CALPULSER_ON > 0) { 
            // read TestBed Calpulser waveform measured (before pulser)
            ReadCalPulserWF(string(getenv("ARA_SIM_DIR"))+"/data/CalPulserWF.txt", settings1);
        }

        if(settings1->DETECTOR_STATION > 0){
            cout <<" Reading trigger formation values for this station and configuration from file:"<<endl;
            char the_trig_filename[500];
            sprintf(the_trig_filename, "trigger/delays_masking_A%d_C%d.csv",
                                       settings1->DETECTOR_STATION,  settings1->DETECTOR_STATION_LIVETIME_CONFIG);
            sprintf(the_trig_filename, "%s", StationDataFile(the_trig_filename, settings1->REPLICATE_2024_STATION_DATA > 0).c_str());
            cout << the_trig_filename <<endl;
            ReadTrig_Delays_Masking(std::string(the_trig_filename), settings1);
        }
        else{
            cout <<"    Trigger formation file does not exist for this station"<<endl;
            cout<<"     Reading standard trigger formation values"<<endl;
            ReadTrig_Delays_Masking(string(getenv("ARA_SIM_DIR"))+"/data/trigger/delays_masking_custom.csv", settings1);
        }
        
        //for A1 ICRR/ATRI differentiation
        if (settings1->DETECTOR_STATION_ARAROOT==1) {
            cout << "\n A1 is being simulated as an ICRR" << endl;
        }
        else if (settings1->DETECTOR_STATION_ARAROOT==100) {
            cout << "\n A1 is being simulated as an ATRI" << endl;
        }

    } // if mode == 4

    /////////////////////////////////////////////////////////////////////////////
    else if (mode == 5){
        // Simulates ARA05 + PA station(s)
        // Detector setup according to the real station's configuration 
        //  over time specified by DETECTOR_STATION settings parameter
        //  Options available: 
        //   1: Jan 2018 - Dec 2018 (PA channels only)
        //   2: October 2019 - Jan 2020 (All PA channels and 1 A5 channel)
        //   3: Jan 2020 - present (PA + 7 VPols from A5)
   
        cout << "Simulating realistic ARA05 and Phased Array." << endl;


        // Initialize number of stations
        params.number_of_stations = 1;

        // Initialize parameters that haven't changed over time
        // Distances are in meters
        params.antenna_orientation = 0;     // all antennas facing x
        params.bore_hole_antenna_layout = settings1->BORE_HOLE_ANTENNA_LAYOUT;
        params.core_x = 10000.; 
        params.core_y = 10000.; 
        params.number_of_surfaces_station = 0; 
        params.stations_per_side = 1; 
        params.station_spacing = 2000.;
        double R_string = 10.;  
        double R_surface = 60.;

        // Initialize parameters that have changed over time
        if (settings1->DETECTOR_STATION==1){ // Using all vanilla VPols
            params.number_of_antennas = 25;
            params.number_of_strings = 5;
            params.number_of_strings_station = 5;
        }
        else if (settings1->DETECTOR_STATION==2){ // Using 1 vanilla VPol
            params.number_of_antennas = 10;
            params.number_of_strings = 2;
            params.number_of_strings_station = 2;
        }
        else if (settings1->DETECTOR_STATION==3){ // Using 7 vanilla VPols
            params.number_of_antennas = 16;
            params.number_of_strings = 5;
            params.number_of_strings_station = 5;
        }
        else {
            cerr << "Input DETECTOR_STATION is invalid for PA DETECTOR " << mode << endl;
            throw runtime_error("Invalid DETECTOR_STATION for PA DETECTOR");
        }


        // Build Station/String/Antenna Vectors 
        for (int i=0; i<params.number_of_stations; i++) {
            stations.push_back(temp_station);

            // Build Phased Array string
            stations[i].strings.push_back(temp_string);
            for (int l=0; l<9; l++) { 
                stations[i].strings[0].antennas.push_back(temp_antenna);
            }

            // Build additional strings attached to PA
            // Only PA Attached to PA DAQ in DETECTOR_STATION == 1
            if (settings1->DETECTOR_STATION == 2){ // 1 Vanilla VPol from 1 string attached to PA DAQ
                stations[i].strings.push_back(temp_string);
                stations[i].strings[1].antennas.push_back(temp_antenna); // A5E 24, A5RF  7, PA  5 
            }
            else if (settings1->DETECTOR_STATION == 3){ // 7 Vanilla VPols from 4 strings attached to PA DAQ
                stations[i].strings.push_back(temp_string);
                stations[i].strings[1].antennas.push_back(temp_antenna); // A5E  0, A5RF  4, PA 12, AraSim s0a0
                stations[i].strings[1].antennas.push_back(temp_antenna); // A5E  1, A5RF  0, PA 13, AraSim s0a2
                stations[i].strings.push_back(temp_string);
                stations[i].strings[2].antennas.push_back(temp_antenna);   // A5E 16, A5RF  6, PA 10, AraSim s1a0
                stations[i].strings.push_back(temp_string);
                stations[i].strings[3].antennas.push_back(temp_antenna);   // A5E 24, A5RF  7, PA  5, AraSim s2a0
                stations[i].strings[3].antennas.push_back(temp_antenna);   // A5E 25, A5RF  3, PA 11, AraSim s2a2
                stations[i].strings.push_back(temp_string);
                stations[i].strings[4].antennas.push_back(temp_antenna);  // A5E  8, A5RF  5, PA 14, AraSim s3a0
                stations[i].strings[4].antennas.push_back(temp_antenna); // A5E  9, A5RF  1, PA 15, AraSim s3a2
            }
        } // for i in number_of_stations (building vectors)


        // Set station locations by iterating through number_of_stations
        int station_count = 0;
        int side_step;
        double next_dir = PI*2./3;
        for (int istation = 0; istation < (int)params.number_of_stations; istation++) 
        {
            if (station_count < (int)params.number_of_stations - 1) {

                if ( station_count < 6 ) { // first layer
                    stations[station_count].SetX( params.core_x + (double)params.station_spacing * cos( (PI/3.) * (double)station_count ) );
                    stations[station_count].SetY( params.core_y + (double)params.station_spacing * sin( (PI/3.) * (double)station_count ) );
                } // end first layer
                else if ( station_count < 18 ) { // second layer

                    // if the first outter layer station
                    if ( station_count == 6 ) {
                        side_step = 2;
                        stations[station_count].SetX( params.core_x + (double)params.station_spacing * 2. );
                        stations[station_count].SetY( params.core_y );
                    }
                    // after first station
                    else { 
                        if ( side_step > 0 ) {
                            stations[station_count].SetX( stations[station_count-1].GetX() + (double)params.station_spacing * cos(next_dir) );
                            stations[station_count].SetY( stations[station_count-1].GetY() + (double)params.station_spacing * sin(next_dir) );
                            side_step--;
                        }
                        else {
                            side_step = 1;
                            next_dir+=PI/3.; // rotate
                            stations[station_count].SetX( stations[station_count-1].GetX() + (double)params.station_spacing * cos(next_dir) );
                            stations[station_count].SetY( stations[station_count-1].GetY() + (double)params.station_spacing * sin(next_dir) );
                        }
                    }
                } // end second layer
                else if ( station_count < 36 ) { // third layer

                    // if the first outter layer station
                    if ( station_count == 6 ) {
                        side_step = 3;
                        stations[station_count].SetX( params.core_x + (double)params.station_spacing * 3. );
                        stations[station_count].SetY( params.core_y );
                    }
                    // after first station
                    else { 
                        if ( side_step > 0 ) {
                            stations[station_count].SetX( stations[station_count-1].GetX() + (double)params.station_spacing * cos(next_dir) );
                            stations[station_count].SetY( stations[station_count-1].GetY() + (double)params.station_spacing * sin(next_dir) );
                            side_step--;
                        }
                        else {
                            side_step = 2;
                            next_dir+=PI/3.; // rotate
                            stations[station_count].SetX( stations[station_count-1].GetX() + (double)params.station_spacing * cos(next_dir) );
                            stations[station_count].SetY( stations[station_count-1].GetY() + (double)params.station_spacing * sin(next_dir) );
                        }
                    }

                } // end third layer

                station_count++;
            }
            else if (station_count < (int)params.number_of_stations) {
                stations[station_count].SetX( params.core_x );
                stations[station_count].SetY( params.core_y );
                station_count++;
            }
            else {
                cout<<"\n\tError, too many stations !"<<endl;
            }
        } // finished iterating over stations to set locations


        // set antenna values from parameters and set station positions
        if (settings1->READGEOM == 0) {  // idealized geometry
            for (int i=0; i < stations.size(); i++) {
                // Set Phased Array locations (load bottom to top)
                stations[i].strings[0].SetX( stations[i].GetX()  );
                stations[i].strings[0].SetY( stations[i].GetY()  );
                stations[i].strings[0].antennas[0].SetZ(-184.79); // PA 9
                stations[i].strings[0].antennas[1].SetZ(-182.79); // PA 8
                stations[i].strings[0].antennas[2].SetZ(-180.79); // PA 7
                stations[i].strings[0].antennas[3].SetZ(-178.75); // PA 6
                stations[i].strings[0].antennas[4].SetZ(-176.70); // PA 4
                stations[i].strings[0].antennas[5].SetZ(-175.68); // PA 3
                stations[i].strings[0].antennas[6].SetZ(-174.66); // PA 2
                stations[i].strings[0].antennas[7].SetZ(-173.65); // PA 1
                stations[i].strings[0].antennas[8].SetZ(-172.635); // PA 0

                // Set ARA5 string locations
                // DETECTOR_STATION == 1 has no ARA5 strings attached to PA DAQ
                if (settings1->DETECTOR_STATION == 2){
                    stations[i].strings[1].SetX( stations[i].GetX() + 12.33); // A5E 24 
                    stations[i].strings[1].SetY( stations[i].GetY() - 31.89); 
                }
                else if (settings1->DETECTOR_STATION == 3){
                    stations[i].strings[1].SetX( stations[i].GetX() + 29.63); // A5E 0 & 1
                    stations[i].strings[1].SetY( stations[i].GetY() -  3.30);
                    stations[i].strings[2].SetX( stations[i].GetX() - 12.96); // A5E 16
                    stations[i].strings[2].SetY( stations[i].GetY() -  8.65);
                    stations[i].strings[3].SetX( stations[i].GetX() + 12.33); // A5E 24 & 25 
                    stations[i].strings[3].SetY( stations[i].GetY() - 31.89);
                    stations[i].strings[4].SetX( stations[i].GetX() +  1.55); // A5E 8 & 9
                    stations[i].strings[4].SetY( stations[i].GetY() + 15.66);

                }

                // Set ARA5 antenna depths
                // DETECTOR_STATION == 1 has no ARA5 antennas attached to PA DAQ
                if (settings1->DETECTOR_STATION == 2){
                    // Dont actually remember if it was ch16 that was not plugged in or not
                    cout << "Using 1 ARA05 vanilla Vpol" << endl;
                    stations[i].strings[1].antennas[0].SetZ(-190.86); // A5E 24, A5RF  7, PA  5
                }
                else if (settings1->DETECTOR_STATION == 3){
                    cout << "Using 7 ARA05 vanilla Vpols" << endl;
                    stations[i].strings[1].antennas[0].SetZ(-194.739); // A5E  0, A5RF  4, PA 12, AraSim s0a0
                    stations[i].strings[1].antennas[1].SetZ(-165.0948); // A5E  1, A5RF  0, PA 13, AraSim s0a2
                    stations[i].strings[2].antennas[0].SetZ(-177.75);   // A5E 16, A5RF  6, PA 10, AraSim s1a0
                    stations[i].strings[3].antennas[0].SetZ(-190.86);   // A5E 24, A5RF  7, PA  5, AraSim s2a0
                    stations[i].strings[3].antennas[1].SetZ(-161.02);   // A5E 25, A5RF  3, PA 11, AraSim s2a2
                    stations[i].strings[4].antennas[0].SetZ(-196.2045);  // A5E  8, A5RF  5, PA 14, AraSim s3a0
                    stations[i].strings[4].antennas[1].SetZ(-166.5366); // A5E  9, A5RF  1, PA 15, AraSim s3a2
                }

                // Set all antennas to VPOL (1 for HPOL)
                stations[i].strings[0].antennas[0].type = 1; // PA Hpol
                stations[i].strings[0].antennas[1].type = 1; // PA Hpol 
                for (int l=2; l<9; l++) {  // PA Vpols
                    stations[i].strings[0].antennas[l].type = 0;
                }
                
                if (settings1->DETECTOR_STATION > 1){ // Set all vanilla antennas to VPol
                    for (int k=1; k<stations[i].strings.size(); k++) {
                        for (int l=0; l<stations[i].strings[k].antennas.size(); l++) { 
                            stations[i].strings[k].antennas[l].type = 0;
                        }
                    } 
                }

                // Orient all antennas in x direction
                for (int k=0; k<stations[i].strings.size(); k++) {
                    for (int l=0; l<stations[i].strings[k].antennas.size(); l++) { 
                        stations[i].strings[k].antennas[l].orient = 0;
                    }
                } 

                // Calculate the number of antennas created
                stations[i].number_of_antennas = 0;
                max_number_of_antennas_station = 0;
                for (int k=0; k<stations[i].strings.size(); k++) {
                    stations[i].number_of_antennas += stations[i].strings[k].antennas.size();
                    max_number_of_antennas_station += stations[i].strings[k].antennas.size();
                } 

            } // end for i in number_of_stations

        } // if idealized geometry
        
        ReadAllAntennaGains(settings1);
        ReadAllAntennaImpedance(settings1);

        //Read the noise figures
        ReadNoiseFigure(string(getenv("ARA_SIM_DIR"))+"/data/ARA02_noiseFig.txt", settings1);

        // read filter file!!
        ReadFilter(string(getenv("ARA_SIM_DIR"))+"/data/filter.csv", settings1);
        // read preamp gain file!!
        ReadPreamp(string(getenv("ARA_SIM_DIR"))+"/data/preamp.csv", settings1);
        // read FOAM gain file!!
        ReadFOAM(string(getenv("ARA_SIM_DIR"))+"/data/FOAM.csv", settings1);
        // read gain offset for chs file!!
        ReadGainOffset_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/preamp_ch_gain_offset.csv", settings1);// only TestBed for now
        // read threshold offset for chs file!!
        ReadThresOffset_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/threshold_offset.csv", settings1);// only TestBed for now
        // read threshold values for chs file
        ReadThres_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/thresholds_TB.csv", settings1);// only TestBed for now

        // read system temperature for chs file!!
        if (settings1->NOISE_CHANNEL_MODE!=0) { 
            ReadTemp_TestBed(string(getenv("ARA_SIM_DIR"))+"/data/system_temperature.csv", settings1);// only TestBed for now
        }

        // Load in detector_specific noise if requested
        if(settings1->NOISE==1){
            cout <<"Reading in situ PA noise for this station and configuration from file: " <<endl;
            char the_rayleigh_filename[500];
            sprintf(the_rayleigh_filename, "%s/data/noise/sigmavsfreq_PA_config_%d.csv", getenv("ARA_SIM_DIR"),
                                           settings1->DETECTOR_STATION_LIVETIME_CONFIG);
            cout << the_rayleigh_filename << endl;
            ReadRayleighFit_DeepStation(std::string(the_rayleigh_filename), settings1);
        }

        // read total elec. chain response file!!
        cout << "start read elect chain" << endl;
        if (settings1 -> CUSTOM_ELECTRONICS == 0) {
            //read the standard ARA electronics
            char the_gain_filename[500];
            if(settings1->DETECTOR_STATION_LIVETIME_CONFIG == -1 || settings1->ELECTRONICS_ANTENNA_CONSISTENCY==1) {
                sprintf(the_gain_filename, "%s/data/gain/PA_Electronics_TotalGainPhase.csv", getenv("ARA_SIM_DIR")); 
                cout << " Reading standard PA electronics response from file:" << endl;
                cout << the_gain_filename <<endl;
            }
            else{
                sprintf(the_gain_filename, "%s/data/gain/In_situ_Electronics_PA_C%d.csv", getenv("ARA_SIM_DIR"), 	
                                           settings1->DETECTOR_STATION_LIVETIME_CONFIG);
                cout <<" Reading in situ ARA electronics response for the PA and this configuration from file:"<<endl;	
                cout << the_gain_filename <<endl;
            }

            ReadElectChain(std::string(the_gain_filename), settings1);
            if(settings1->ELECTRONICS_ANTENNA_CONSISTENCY==1) {
                if(settings1->NOISE==1) {
                    cout << " Recalculating in situ electronic response amplitude to ensure consistency with antenna model used here." << endl;
                    ReadAmplifierNoiseFigure(settings1); // load amplifier noise figure
                    CalculateElectChain(settings1); // calculate consistent electronics chain gain amplitude
                }
                else {
                    cerr << "WARNING - Antenna model used to calculate in situ gain model may not match that used in this simulation!" << endl;
                    cerr << "\t To ensure consistency load an in-situ noise model with NOISE = 1." << endl;
                } 
            }
        } 
        else if (settings1 -> CUSTOM_ELECTRONICS == 1) {
            //read a custom user defined electronics gain
            cout << "     Reading custom PA electronics response" << endl;
            ReadElectChain(string(getenv("ARA_SIM_DIR"))+"/data/PA_custom_electronics.txt", settings1);
        }
        cout << "done read elect chain" << endl;

        // if calpulser case
        if (settings1 -> CALPULSER_ON > 0) {
            // read TestBed Calpulser waveform measured (before pulser)
            ReadCalPulserWF(string(getenv("ARA_SIM_DIR"))+"/data/CalPulserWF.txt", settings1);
            // But warn the use if we have this set AND we're simulating more than one station
            if (params.number_of_stations != 1){
                cout<<"Warning: You're simulating calpulser events for an array of stations. ";
                cout<<"You may receive unexpected results. "<<endl;
                cout<<"    settings1->CALPULSER_ON:   "<<settings1->CALPULSER_ON<<endl;
                cout<<"    params.number_of_stations: "<<params.number_of_stations<<endl;
            }
        }

    } // if mode == 5

    /////////////////////////////////////////////////////////////////////////////   

    // add additional depth if it's on
    AddAdditional_Depth(settings1);

    // change coordinate from flat surface to curved Earth surface
    FlattoEarth_ARA_sharesurface(icesurface); // this one will share the lowest surface at each station.

    getDiodeModel(settings1); // set diode_real and fdiode_real values.

}


inline void Detector::ReadAllAntennaGains(Settings *settings1){
    //Initialize strings for gain file names.
    std::string VgainFile;
    std::string VgainTopFile;
    std::string HgainFile;
    std::string TxgainFile;    
    
    //Adding step to read Tx gain.  Will hardcode to PVA gain for now.
    TxgainFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/PVA_RealizedGainAndPhase_Copol_Kansas2024.txt";     
    
    if (settings1->ANTENNA_MODE == 0){
        // use the orignal Vpol/Hpol gains
        VgainFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/ARA_bicone6in_output.txt";
        VgainTopFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/ARA_bicone6in_output.txt";
        HgainFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/ARA_dipoletest1_output.txt";    
    }
    else if (settings1->ANTENNA_MODE == 1) {
        // use the gains as Thomas had them circa 2016
        // which notably include different gain files for top and bottom vpol antennas
        // but the same gain for hpol.
        // These were updated in Nov 2020 by BAC so that the value stored in the 'SWR' variable
        // is actually SWR (previously they were transmission coefficient, as identified by MYL in Jan 2020).
        // To calculate the SWR, brian did reflection_coefficient = sqrt(1-transmission_coefficient^2)
        // and then SWR = (1+reflection_coefficient)/(1-reflection_coefficient).
        VgainFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/ARA_bicone6in_output_updated2020.txt";
        VgainTopFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/ARA_VPresult_topTrec_updated2020.txt";
        HgainFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/ARA_dipoletest1_output_updated2020.txt";        
    }
    else if (settings1->ANTENNA_MODE == 2){
        // pull a "trick" and substitue the ARIANNA LPDAs for the antennas
        VgainFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/Arianna_WIPLD_hpol.dat";
        VgainTopFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/Arianna_WIPLD_hpol.dat";
        HgainFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/Arianna_WIPLD_hpol.dat";         
    }
    else if(settings1->ANTENNA_MODE == 3){
        // load the Chiba XFDTD models
        // same gain for top and bottom
        VgainFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/Vpol_original_CrossFeed_150mmHole_Ice_ARASim.txt";
        VgainTopFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/Vpol_original_CrossFeed_150mmHole_Ice_ARASim.txt";
        HgainFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/Hpol_original_150mmHole_Ice_ARASim.txt";         
    }
    else if (settings1->ANTENNA_MODE == 4){
        // load the Chiba in-situ models
        // same gain for top and bottom
        VgainFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/In_situ_VPol_Model.txt";
        VgainTopFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/In_situ_VPol_Model.txt";
        HgainFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/In_situ_HPol_Model.txt";         
    }
    else if (settings1->ANTENNA_MODE == 5) { //Adding antenna mode for Kansas lab measurements.
        VgainFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/ARA_BVpol_RealizedGainAndPhase_Copol_Kansas2024.txt.gz";
        VgainTopFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/ARA_TVpol_RealizedGainAndPhase_Copol_Kansas2024.txt.gz";
        HgainFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/ARA_Hpol_RealizedGainAndPhase_Copol_Kansas2024.txt.gz";         
        if (settings1->REPLICATE_2024_GAIN_FILES > 0) { // the b44a913 tables: 60 freqs 83.33-1066.67 MHz, no "n :" line, SWR < 1
            const string dir = string(getenv("ARA_SIM_DIR"))+"/data/replication_2024/antennas/realizedGain/";
            VgainFile = dir+"ARA_BVpol_RealizedGainAndPhase_Copol_Kansas2024.txt.gz";
            VgainTopFile = dir+"ARA_TVpol_RealizedGainAndPhase_Copol_Kansas2024.txt.gz";
            HgainFile = dir+"ARA_Hpol_RealizedGainAndPhase_Copol_Kansas2024.txt.gz";
        }
    }
    else if (settings1->ANTENNA_MODE == 6) { //Adding antenna mode for custom gains.
        VgainFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/ARA_BVpol_RealizedGainAndPhase_Copol_Custom.txt";
        VgainTopFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/ARA_TVpol_RealizedGainAndPhase_Copol_Custom.txt";
        HgainFile = string(getenv("ARA_SIM_DIR"))+"/data/antennas/realizedGain/ARA_Hpol_RealizedGainAndPhase_Copol_Custom.txt";         
    }
    
    // Check for ALL_ANT_V_ON, then set all antennas to VPol if true
    if (settings1->ALL_ANT_V_ON == 1) {
        HgainFile = VgainFile;
        VgainTopFile = VgainFile;
    }
  
    // set parameters to "unset" values
    freq_step = -1;
    ang_step = -1;
    freq_width = -1;
    freq_init = -1;   
 
    //Read in antenna gain files.
    ReadAntennaGain(VgainFile, settings1, eVPol);
    ReadAntennaGain(VgainTopFile, settings1, eVPolTop);
    ReadAntennaGain(HgainFile, settings1, eHPol);
    ReadAntennaGain(TxgainFile, settings1, eTx);

    // update parameters to reflect what was read-in
    params.freq_step = freq_step;
    params.ang_step = ang_step;
    params.freq_width = freq_width;
    params.freq_init = freq_init;
    
    return;
}
//Defining function that reads in TX antenna impedances
inline void Detector::ReadAllAntennaImpedance(Settings *settings1) {
    
    //Initialize array of impedance filepaths, where the indices correspond to the IMPEDANCE_<> flag in the setup file.
    std::string impedanceFileArray[9] = {string(getenv("ARA_SIM_DIR"))+"/data/antennas/impedance/ARA_Impedance_SimpleApproximation.txt",
                                         string(getenv("ARA_SIM_DIR"))+"/data/antennas/impedance/ARA_BVpol_MohammadData_2024.txt",
                                         string(getenv("ARA_SIM_DIR"))+"/data/antennas/impedance/ARA_TVpol_MohammadData_2024.txt",
                                         string(getenv("ARA_SIM_DIR"))+"/data/antennas/impedance/ARA_Hpol_MohammadData_2024.txt",
                                         string(getenv("ARA_SIM_DIR"))+"/data/antennas/impedance/PVA_Impedance_2023.txt",
                                         string(getenv("ARA_SIM_DIR"))+"/data/antennas/impedance/Impedance_Custom1.txt",
                                         string(getenv("ARA_SIM_DIR"))+"/data/antennas/impedance/Impedance_Custom2.txt",
                                         string(getenv("ARA_SIM_DIR"))+"/data/antennas/impedance/Impedance_Custom3.txt",
                                         string(getenv("ARA_SIM_DIR"))+"/data/antennas/impedance/Impedance_Custom4.txt"};
    //Read in impedances
    //Vpol
    ReadImpedance(impedanceFileArray[settings1->IMPEDANCE_RX_VPOL], &RealImpedanceV, &ImagImpedanceV);
    //Vpol Top
    ReadImpedance(impedanceFileArray[settings1->IMPEDANCE_RX_VPOL_TOP], &RealImpedanceVTop, &ImagImpedanceVTop);    
    //Hpol
    ReadImpedance(impedanceFileArray[settings1->IMPEDANCE_RX_HPOL], &RealImpedanceH, &ImagImpedanceH);
    //Tx
    ReadImpedance(impedanceFileArray[settings1->IMPEDANCE_TX], &RealImpedanceTx, &ImagImpedanceTx);    
    
}//ReadAllAntennaImpedance

// convert the swr into a transmission coefficient
inline double Detector::SWRtoTransCoeff(double swr){
    if(swr < 1.) {
        throw invalid_argument("SWR must be >= 1!");
    }   
 
    double reflection_coefficient = (swr-1.)/(swr+1.);
    double transmission_coefficient = sqrt(1. - pow(reflection_coefficient, 2.));
    return transmission_coefficient;
}

inline void Detector::ReadAntennaGain(string filename, Settings *settings1, EAntennaType type) {

    // define some dummy variables that will point to the real variables
    // where values are stored
    vector<double> * freq;
    vector< vector<double> > * gain;
    vector< vector<double> > * phase;
    vector<double>* transAnt_databin;
    double * source_n;

    // make sure dummy variables point to the right variables 
    switch(type) {
        case(eVPol) :
            freq = &Freq;
            gain = &Vgain;
            phase = &Vphase;
            transAnt_databin = &transV_databin;
            source_n = &antenna_source_medium_n;
            break;
        case(eVPolTop) :
            freq = &Freq;
            gain = &VgainTop;
            phase = &VphaseTop;
            transAnt_databin = &transVTop_databin;
            source_n = &antenna_source_medium_n;
            break;
        case(eHPol) :
            freq = &Freq;
            gain = &Hgain;
            phase = &Hphase;
            transAnt_databin = &transH_databin;
            source_n = &antenna_source_medium_n;
            break;
        case(eTx) :
            freq = &TxFreq;
            gain = &Txgain;
            phase = &Txphase;
            source_n = &Txantenna_source_medium_n;
            break;
        default :
            throw runtime_error("Unknown antenna type!");
    }

    // open the requested file
    unique_ptr<istream> streamPtr;
    ifstream fileTest(filename, ios::binary);

    // Detect gzip by magic bytes
    unsigned char magic[2] = {0};
    fileTest.read(reinterpret_cast<char*>(magic), 2);
    fileTest.close();

    bool isGz = (magic[0] == 0x1f && magic[1] == 0x8b); // check for magic bytes in header indicating the file is of type gzip

    // now actually load the file
    if (!isGz) {
        // Plain text load
        auto f = make_unique<ifstream>(filename);
        if (!f->is_open())
            throw runtime_error("Antenna gain file could not be opened: " + filename);
        streamPtr = move(f);
    } else {
        // Gzip load
        gzFile gz = gzopen(filename.c_str(), "rb");
        if (!gz)
            throw runtime_error("Could not open gz file: " + filename);

        // Decompress entire file into memory
        string buffer;
        char tmp[8192];
        int bytes;
        while ((bytes = gzread(gz, tmp, sizeof(tmp))) > 0) { // load file in chunks of size set by tmp
            buffer.append(tmp, bytes);
        }
        gzclose(gz);

        streamPtr = make_unique<istringstream>(buffer);
    }

    // assign expected object type 
    istream& NecOut = *streamPtr;
 
    // initialize some variables used for read-in
    vector<double> Transm;
    string line;
  
    // clear vector in case there's any lingering data
    gain->clear();
    phase->clear();   
    if(freq_step == -1 || type == eTx) { // only reset if it hasn't been read-in yet
        freq->clear(); 
    }
    
    // check the file opened successfully
    if (!NecOut ) { 
        throw runtime_error("Antenna gain file could not be opened: "+filename);
    }
  
    // read the first line
    getline (NecOut, line);

    // extract source index of refraction
    {
        //put line into a string stream
        stringstream ss(line);

        // break line up into each of its words (i.e. strings separated by whitespace)
        string buff;
        vector<string> words;
        while(ss >> buff) { // >> skips whitespace and just goes to the next word
            words.push_back(buff);
        }

        if(words.size() > 0 && words[0] == "n") { // index included in file; when included expect format like "n : 1.0"
            // make sure it's properly formatted
            if(words.size() != 3) {
                throw runtime_error("Antenna gain file index of refraction not properly formatted! "+filename);
            }

            double buff_n = stof(words[2]);
            
            // always assign if this is the first read-in or its the transmitter
            if(freq_step == -1 || type == eTx) {
                *source_n = buff_n;
            }
            else { // if not the first read-in, check for consistency
                if(buff_n != *source_n) {
                    throw runtime_error("Antenna gain file's index of refraction does not match those already loaded! "+filename);
                }
            }

            getline (NecOut, line); // get next line
        }
        else { // if line doesn't exist in file, do not load another and match target n so no transformation occurs
            cerr << "Index of refraction for antenna gain file " << filename << " could not be "
                 << "determined. Index will adjust to always match local value." << endl;
            *source_n = -1;
        }
    }
            
    // start reading the file 
    while (NecOut.good() ) {
        
        //put line into a string stream
        stringstream ss(line);

        // break line up into each of its words (i.e. strings separated by whitespace)
        string buff;
        vector<string> words;
        while(ss >> buff) { // >> skips whitespace and just goes to the next word
            words.push_back(buff);
        }
        
        // check if this is the start of a new frequency section
        if (words.size() > 0 && words[0] == "freq") {

            // make sure it's properly formatted
            if(words.size() != 4 || words[3] != "MHz") {
                throw runtime_error("Antenna gain file frequency not properly formatted! "+filename);
            }

            // save frequency and check its sensible
            double thisFreq = stof(words[2]);
            if(!std::isfinite(thisFreq)) {
                throw runtime_error("Non-finite frequency value found! "+filename);
            }

            if(freq_step == -1 || type == eTx) { // add frequency if this is the first read-in
                freq->push_back(thisFreq);
            }
            else { // otherwise make sure it matches the values already stored
                int i = (int)Transm.size();

                if(abs(freq->at(i)-thisFreq) > 0.1 ) { // ensure they match to at least 0.1 MHz
                    throw runtime_error("Frequency bins of antenna models do not match! "+filename);
                }
            } 

            // read SWR info line
            getline (NecOut, line);

            // reset the string stream and words vector
            words.clear();
            ss.clear();

            // put new line into string stream and break up line into its words
            ss.str(line);
            while(ss >> buff) {
                words.push_back(buff);
            }

            // check the line is what we expected (SWR info)
            if(words.size() != 3 || words[0] != "SWR") {
                throw runtime_error("Antenna gain file SWR not properly formatted! "+filename);
            }

            // save SWR value, check that its sensible, and calculate corresponding transmittance
            double swr = stof(words[2]);
            if(!std::isfinite(swr)) {
                throw runtime_error("Non-finite SWR value found! "+filename);
            }
            // REPLICATE_2024_GAIN_FILES: the 2024 tables list SWR < 1; 1/SWR gives the transmittance 2024 AraSim computed
            if(settings1->REPLICATE_2024_GAIN_FILES > 0 && swr > 0 && swr < 1) {
                swr = 1./swr;
            }
            Transm.push_back(SWRtoTransCoeff(swr));

            // read in next line but we won't do anything with it
            getline (NecOut, line); //read names (ie column names)
       
            // add new vector to gain and phase
            gain->push_back(vector<double>());
            phase->push_back(vector<double>());
 
        } // end frequency/header read in

        // otherwise we are reading in theta/phi values for a specific frequency
        else {

            // check the line is what we expected (gain for a particular theta/phi)
            if(words.size() != 5) {
                throw runtime_error("Antenna gain file data line not properly formatted! "+filename);
            }
 
            // save dB gain and phase and check they are sensible
            double thisdBGain = stof(words[2]);
            double thisPhase = stof(words[4]);
            if(!std::isfinite(thisdBGain)) {
                throw runtime_error("Non-finite dB gain value found! "+filename);
            }
            if(!std::isfinite(thisPhase)) {
                throw runtime_error("Non-finite phase value found! "+filename);
            }

            // save the (linear) gain and phase into real vectors
            gain->back().push_back(pow(10, thisdBGain/10));  //Importing gain in dB, then converting to linear gain
            phase->back().push_back(thisPhase);

        } // end theta/phi read in       
 
        // read the next line
        getline (NecOut, line);
            
    }// end while NecOut.good

    // skip this for the transmitter case for now since it may not match other models 
    if(type == eTx)
    {
        Tx_freq_width = freq->at(1)-freq->at(0);
        Tx_freq_init = freq->at(0);
        if(settings1->REPLICATE_2024_FREQ_GRID > 0 && fabs(Tx_freq_init - 83.333) < 0.01 && fabs(Tx_freq_width - 16.667) < 0.01) {
            Tx_freq_init = 83.333;   // REPLICATE_2024_FREQ_GRID (see below)
            Tx_freq_width = 16.667;
        }
        
        return;
    }

    // set parameter values if this is the first read-in
    if(freq_step == -1) { 
        freq_step = (int)freq->size();
        ang_step = (int)gain->back().size();
        freq_width = freq->at(1)-freq->at(0);
        freq_init = freq->at(0);   
    }

    // REPLICATE_2024_FREQ_GRID: 2024 AraSim found the table segment with hard-coded freq_init = 83.333, freq_width = 16.667.
    // Current AraSim takes them from the 2-decimal file labels (83.33, 100.00 - 83.33 = 16.67); the 0.0033 MHz/step drift
    // puts bins just above a table frequency into the previous segment (8 bins in 100-500 MHz, up to ~1 deg of phase).
    if(settings1->REPLICATE_2024_FREQ_GRID > 0) {
        if(fabs(freq_init - 83.333) < 0.01 && fabs(freq_width - 16.667) < 0.01) {
            freq_init = 83.333;
            freq_width = 16.667;
            Tx_freq_init = 83.333;   // 2024 used one grid for all antennas
            Tx_freq_width = 16.667;
        }
        else {
            cerr << "WARNING: REPLICATE_2024_FREQ_GRID needs the 83.33 + n*16.67 MHz Kansas grid; ignored for " << filename << endl;
        }
    }

    // check things look sensible
    if(Transm.size() != freq_step) {
        throw runtime_error("Transm has an unexpected length! "+filename);
    }
    if(gain->size() != freq_step) {
        throw runtime_error("gain has an unexpected length! "+filename);
    }
    if(phase->size() != freq_step) { 
        throw runtime_error("phase has an unexpected length! "+filename);
    }
    for(int i = 0; i < freq_step; ++i) {
        if(gain->at(i).size() != ang_step) {
            throw runtime_error("gain vectors have inconsistent length! "+filename);
        }
        if(phase->at(i).size() != ang_step) {
            throw runtime_error("gain vectors have inconsistent length! "+filename);
        }
    }
 
    // skip this for the transmitter case 
    if(type == eTx) {
        return;
    }

    // REPLICATE_2024_TRANSM / _LOWBINS: 2024 AraSim hard-coded freq_step = 56 for ANTENNA_MODE 5/6 while the Kansas tables have
    // 60 frequencies. Each receiver read wrapped around: rows 0-3 got the 1016.67-1066.67 MHz gain/phase, and the frequency
    // array briefly started at 1016.67 MHz when the transmittance was interpolated, so T(f) = T(1016.67 MHz) everywhere.
    // The transmitter file (56 freqs, read last) then restored the frequency array.
    const int freq_step_2024 = 56;
    const bool wrap_2024 = (settings1->ANTENNA_MODE == 5 || settings1->ANTENNA_MODE == 6) && freq_step == 60;  // 2024 table layout
    if(!wrap_2024 && (settings1->REPLICATE_2024_TRANSM > 0 || settings1->REPLICATE_2024_LOWBINS > 0)) {
        cerr << "WARNING: REPLICATE_2024_TRANSM/LOWBINS only apply to 60-frequency tables (use REPLICATE_2024_GAIN_FILES); ignored for " << filename << endl;
    }
    if(wrap_2024) {
        if(settings1->REPLICATE_2024_TRANSM > 0) {
            const double T_2024 = Transm[freq_step_2024];
            for(auto &t : Transm) t = T_2024;
        }
        if(settings1->REPLICATE_2024_LOWBINS > 0) {
            for(int k = 0; k + freq_step_2024 < freq_step; ++k) {
                gain->at(k) = gain->at(k + freq_step_2024);
                phase->at(k) = phase->at(k + freq_step_2024);
            }
        }
    }
   
    const int N = freq_step; 
    double xfreq[N];

    if(freq_step > settings1->DATA_BIN_SIZE/2) {
        throw runtime_error("settings1->DATA_BIN_SIZE not large enough for the number of frequencies");
    }
    vector<double> xfreq_databin(settings1->DATA_BIN_SIZE/2);   // array for FFT freq bin
    double trans_databin[settings1->DATA_BIN_SIZE/2];   // array for gain in FFT bin
    double df_fft;
    
    df_fft = 1./ ( (double)(settings1->DATA_BIN_SIZE) * settings1->TIMESTEP );
    
    // now below are values that shared in all channels
    for (int i=0; i<freq_step; i++) {  // copy values
        xfreq[i] = Freq[i];
    }
    for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) {     // this one is for DATA_BIN_SIZE
        xfreq_databin[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
    }    

    // store the frequency bins used (should be okay to overwrite since all antenna types have same binning since it's defined here)
    trans_freq = xfreq_databin;   
 
    Tools::SimpleLinearInterpolation( freq_step-1, xfreq, &Transm[0], settings1->DATA_BIN_SIZE/2, &xfreq_databin[0], trans_databin );
    for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) {    // this one is for DATA_BIN_SIZE
        if(!std::isfinite(trans_databin[i])) {
            throw runtime_error("Non-finite FFT gain value found! "+filename);
        }
        transAnt_databin->push_back(trans_databin[i]); // from Hz to MHz
    }

    return;
} 

// linearly interpolate the transmittance for a channel at a particular frequency (OutZero == extrapolation is fixed to return 0)
double Detector::GetTransm_OutZero(int ch, double freq, double antenna_target_medium_n) {
    
  // check that target index of refraction is sensible
  if(antenna_target_medium_n < 1.0) {
      throw runtime_error("Target medium index of refraction is invalid: " + to_string(antenna_target_medium_n));
  }
 
  // scale frequency according to ratio of media indices of refraction
  // if source medium n is a valid value scale the frequency, otherwise do not
  // NOTE: this function only support receiver antennas
  double freq_scaled = (antenna_source_medium_n >= 1)? freq * antenna_target_medium_n / antenna_source_medium_n : freq; 

  ch = ch%16; // to match the convention of Detector::GetTransm_databin

  vector<double>* transm; 
  if(ch < 4)
      transm = &transVTop_databin;
  else if(ch < 8)
      transm = &transV_databin;
  else
      transm = &transH_databin;

  const int nFreq = (int)trans_freq.size();
  const double dfreq = trans_freq[1] - trans_freq[0]; 
  const int bin = (int)( (freq_scaled - trans_freq[0]) / dfreq )+1;

  if(freq_scaled == trans_freq[0])
    return transm->front();
  
  if(freq_scaled == trans_freq.back())
    return transm->back();
 
  if(bin <= 0 || bin >= nFreq)
    return 0;

  const double m = (transm->at(bin) - transm->at(bin-1))/(trans_freq[bin] - trans_freq[bin-1]);
  const double b = transm->at(bin-1); 
  
  return m*(freq_scaled - trans_freq[bin-1]) + b; 

}

double Detector::GetGainBin(int ifreq, int itheta, int iphi, int ant_m, int string_number, int ant_number, bool useInTransmitterMode) {
    
    //Initialize pointer to dynamically point to the gain for chosen antenna.  The structure of this pointer matches that of the global gain arrays defined in Detector.h.
    vector<vector<double> > *tempGain = nullptr;

    vector<double> * F;   
 
    //Assign local pointer to gain array specified in the function argument
    //VPol Rx
    if ( Detector_mode == 5 ){ // Phased Array mode
        if ( useInTransmitterMode ) {
            tempGain = &Txgain; // Transmitter mode
        }
        else if ( ant_m == 1 ) {
            tempGain = &Hgain; // PA Hpols
        }
        else {
            if ( string_number == 0 ) { 
                tempGain = &Vgain; // PA Vpols
            }
            else {
                if ( ant_number == 1 ) { 
                    tempGain = &VgainTop; // A5 Top VPols
                }
                else { 
                    tempGain = &Vgain; // A5 Bottom Vpols
                }
            }
        }
    }
    else { // Traditional Station mode
        //Tx
        if (useInTransmitterMode) { 
            tempGain = &Txgain;
        }
        else if (ant_m == 0) {
            if (ant_number == 0) { 
                tempGain = &Vgain;
            }
            else if (ant_number == 2) { 
                tempGain = &VgainTop;
            }
        }
        //HPol Rx
        else if (ant_m == 1) { 
            tempGain = &Hgain;
        }
        else { 
            throw runtime_error("In GetGain_1D_OutZero: No appropriate gain model for this simulation setup.");
        }
    }

    if(useInTransmitterMode) {
        F = &TxFreq;
    }
    else {
        F = &Freq;
    }  
 

    // check if angles range actually theta 0-180, phi 0-360
    int i = itheta;
    int j = iphi;

    if ( j == 72 ) { 
        j = 0;
    }

    int angle_bin = 37*j+i;

    return tempGain->at(ifreq).at(angle_bin); 
    
}

double Detector::GetGain(double freq, double theta, double phi, int ant_m, int ant_o, double antenna_target_medium_n) { // using Interpolation on multidimensions!
   
    // check that target index of refraction is sensible
    if(antenna_target_medium_n < 1.0) {
        throw runtime_error("Target medium index of refraction is invalid: " + to_string(antenna_target_medium_n));
    }
   
    // scale frequency according to ratio of media indices of refraction
    // if source medium n is a valid value scale the frequency, otherwise do not
    // NOTE: this function only support receiver antennas
    double freq_scaled = (antenna_source_medium_n >= 1)? freq * antenna_target_medium_n / antenna_source_medium_n : freq; 
 
    // change antenna facing orientation
    if (ant_o == 0) {
        // no change...
    }
    else if (ant_o == 1) {
        if (phi - 90. >= 0.) { 
            phi = phi - 90.;
        }
        else { 
            phi = 360. + phi - 90.;
        }
    }
    else if (ant_o == 2) {
        if (phi - 180. >= 0.) { 
            phi = phi - 180.;
        }
        else { 
            phi = 360. + phi - 180.;
        }
    }
    else if (ant_o == 3) {
        if (phi - 270. >= 0.) { 
            phi = phi - 270.;
        }
        else { 
            phi = 360. + phi - 270.;
        }
    }
    else {
        cout<<"Wrong option selected for antenna orientation "<<ant_o<<" !!"<<endl;
        cout<<"ant_o will be replaced from "<<ant_o<<" to 0"<<endl;
    }
    // end changing antenna orientation
    
    
    int i = (int)(theta/5.);
    int j = (int)(phi/5.);
    
    double thetai = 5.*( (int)(theta/5.) );
    double thetai1 = 5.*( (int)(theta/5.) + 1.);
    double phij = 5.*( (int)(phi/5.) );
    double phij1 = 5.*( (int)(phi/5.) + 1.);
    
    double t = (theta - thetai)/(thetai1 - thetai);
    double u = (phi - phij)/(phij1 - phij);
    
    // in case when freq is out of nec2 freq range. use nearest min/max freq bin value. 
    if ( freq_scaled < freq_init ) { 
        //cout<<"Frequency value is smaller than frequency range with Gain."<<endl;
        //cout<<"Frequency value "<<freq<<" will be replaced to minimum frequency value "<<freq_init<<endl;
        freq_scaled = freq_init;
    }
    else if ( freq_scaled > (freq_init + freq_width*((double)freq_step-1.) ) ) { 
        //cout<<"Frequency value is bigger than frequency range with Gain."<<endl;
        //cout<<"Frequency value "<<freq<<" will be replaced to maximum frequency value "<< freq_init + freq_width*((double)freq_step-1.) - 0.01 <<endl;
        freq_scaled = freq_init + freq_width*((double)freq_step-1.) - 0.01;
    }
    
    int fx1 = (int)( (freq_scaled - freq_init)/freq_width );
    int fx2 = fx1 + 1;
    
    double Gij, Gi1j, Gij1, Gi1j1, Gout1, Gout2, Gout;
    
    if (ant_m == 0) {   // for V pol antenna!!
        Gij = Vgain[fx1][(int)(37*j+i)];
        Gi1j = Vgain[fx1][(int)(37*j+i+1)];
        if ( j == 71 ) {    // doing this as maximum phi is 355 deg
            Gij1 = Vgain[fx1][(int)(i)];
            Gi1j1 = Vgain[fx1][(int)(i+1)];
        }
        else {
            Gij1 = Vgain[fx1][(int)(37*(j+1)+i)];
            Gi1j1 = Vgain[fx1][(int)(37*(j+1)+i+1)];
        }
        
        Gout1 = (1.-t)*(1.-u)*Gij + t*(1.-u)*Gi1j + t*u*Gi1j1 + (1.-t)*u*Gij1;  //Gain at nearest smaller freq bin
        
        Gij = Vgain[fx2][(int)(37*j+i)];
        Gi1j = Vgain[fx2][(int)(37*j+i+1)];
        if ( j == 71 ) {    // doing this as maximum phi is 355 deg
            Gij1 = Vgain[fx2][(int)(i)];
            Gi1j1 = Vgain[fx2][(int)(i+1)];
        }
        else {
            Gij1 = Vgain[fx2][(int)(37*(j+1)+i)];
            Gi1j1 = Vgain[fx2][(int)(37*(j+1)+i+1)];
        }
        
        Gout2 = (1.-t)*(1.-u)*Gij + t*(1.-u)*Gi1j + t*u*Gi1j1 + (1.-t)*u*Gij1;  //Gain at nearest higher freq bin
        
    }
    
    else if (ant_m == 1) {   // for H pol antenna!!
        Gij = Hgain[fx1][(int)(37*j+i)];
        Gi1j = Hgain[fx1][(int)(37*j+i+1)];
        if ( j == 71 ) {
            Gij1 = Hgain[fx1][(int)(i)];
            Gi1j1 = Hgain[fx1][(int)(i+1)];
        }
        else {
            Gij1 = Hgain[fx1][(int)(37*(j+1)+i)];
            Gi1j1 = Hgain[fx1][(int)(37*(j+1)+i+1)];
        }
        
        Gout1 = (1.-t)*(1.-u)*Gij + t*(1.-u)*Gi1j + t*u*Gi1j1 + (1.-t)*u*Gij1;  //Gain at nearest smaller freq bin
        
        Gij = Vgain[fx2][(int)(37*j+i)];
        Gi1j = Vgain[fx2][(int)(37*j+i+1)];
        if ( j == 71 ) {    // doing this as maximum phi is 355 deg
            Gij1 = Vgain[fx2][(int)(i)];
            Gi1j1 = Vgain[fx2][(int)(i+1)];
        }
        else {
            Gij1 = Vgain[fx2][(int)(37*(j+1)+i)];
            Gi1j1 = Vgain[fx2][(int)(37*(j+1)+i+1)];
        }
        
        Gout2 = (1.-t)*(1.-u)*Gij + t*(1.-u)*Gi1j + t*u*Gi1j1 + (1.-t)*u*Gij1;  //Gain at nearest higher freq bin
    }
    
    else {
        cout<<"There is no antenna type : "<<ant_m<<" !!"<<endl;
        cout<<"Will return Gain = 0 !!"<<endl;
        Gout1 = 0.;
        Gout2 = 0.;
    }
    
    Gout = ((Gout2 - Gout1)/freq_width) * ( freq_scaled - (freq_init + fx1*freq_width) ) + Gout1; // get linear interpolation between two nearest freq bin.
    
    if ( Gout < 0. ) { // gain can not go below 0
    	Gout = 0.;
    }
    
    return Gout;
    
}


double Detector::GetGain(double freq, double theta, double phi, int ant_m, double antenna_target_medium_n) {
   
    // check that target index of refraction is sensible
    if(antenna_target_medium_n < 1.0) {
        throw runtime_error("Target medium index of refraction is invalid: " + to_string(antenna_target_medium_n));
    }
 
    // scale frequency according to ratio of media indices of refraction
    // if source medium n is a valid value scale the frequency, otherwise do not
    // NOTE: this function only support receiver antennas
    double freq_scaled = (antenna_source_medium_n >= 1)? freq * antenna_target_medium_n / antenna_source_medium_n : freq; 
    
    //Parameters params;
    
    int i = (int)(theta/5.);
    int j = (int)(phi/5.);
    
    double thetai = 5.*( (int)(theta/5.) );
    double thetai1 = 5.*( (int)(theta/5.) + 1.);
    double phij = 5.*( (int)(phi/5.) );
    double phij1 = 5.*( (int)(phi/5.) + 1.);
    
    double t = (theta - thetai)/(thetai1 - thetai);
    double u = (phi - phij)/(phij1 - phij);
    
    
    // in case when freq is out of nec2 freq range. use nearest min/max freq bin value. 
    if ( freq_scaled < freq_init ) { 
        //cout<<"Frequency value is smaller than frequency range with Gain."<<endl;
        //cout<<"Frequency value "<<freq<<" will be replaced to minimum frequency value "<<freq_init<<endl;
        freq_scaled = freq_init; 
    }
    else if ( freq_scaled > (freq_init + freq_width*((double)freq_step - 1.) ) ) { 
        //cout<<"Frequency value is bigger than frequency range with Gain."<<endl;
        //cout<<"Frequency value "<<freq<<" will be replaced to maximum frequency value "<< freq_init + freq_width*((double)freq_step-1.) - 0.01 <<endl;
        freq_scaled = freq_init + freq_width*((double)freq_step-1.) - 0.01;
    }
    
    int fx1 = (int)( (freq_scaled - freq_init)/freq_width );
    int fx2 = fx1 + 1;
    
    double Gij, Gi1j, Gij1, Gi1j1, Gout1, Gout2, Gout;
    
    if (ant_m == 0) {   // for V pol antenna!!
        Gij = Vgain[fx1][(int)(37*j+i)];
        Gi1j = Vgain[fx1][(int)(37*j+i+1)];
        if ( j == 71 ) {    // doing this as maximum phi is 355 deg
            Gij1 = Vgain[fx1][(int)(i)];
            Gi1j1 = Vgain[fx1][(int)(i+1)];
        }
        else {
            Gij1 = Vgain[fx1][(int)(37*(j+1)+i)];
            Gi1j1 = Vgain[fx1][(int)(37*(j+1)+i+1)];
        }
        
        Gout1 = (1.-t)*(1.-u)*Gij + t*(1.-u)*Gi1j + t*u*Gi1j1 + (1.-t)*u*Gij1;  //Gain at nearest smaller freq bin
        
        Gij = Vgain[fx2][(int)(37*j+i)];
        Gi1j = Vgain[fx2][(int)(37*j+i+1)];
        if ( j == 71 ) {    // doing this as maximum phi is 355 deg
            Gij1 = Vgain[fx2][(int)(i)];
            Gi1j1 = Vgain[fx2][(int)(i+1)];
        }
        else {
            Gij1 = Vgain[fx2][(int)(37*(j+1)+i)];
            Gi1j1 = Vgain[fx2][(int)(37*(j+1)+i+1)];
        }
        
        Gout2 = (1.-t)*(1.-u)*Gij + t*(1.-u)*Gi1j + t*u*Gi1j1 + (1.-t)*u*Gij1;  //Gain at nearest higher freq bin
        
    }
    
    else if (ant_m == 1) {   // for H pol antenna!!
        Gij = Hgain[fx1][(int)(37*j+i)];
        Gi1j = Hgain[fx1][(int)(37*j+i+1)];
        if ( j == 71 ) {
            Gij1 = Hgain[fx1][(int)(i)];
            Gi1j1 = Hgain[fx1][(int)(i+1)];
        }
        else {
            Gij1 = Hgain[fx1][(int)(37*(j+1)+i)];
            Gi1j1 = Hgain[fx1][(int)(37*(j+1)+i+1)];
        }
        
        Gout1 = (1.-t)*(1.-u)*Gij + t*(1.-u)*Gi1j + t*u*Gi1j1 + (1.-t)*u*Gij1;  //Gain at nearest smaller freq bin
        
        Gij = Hgain[fx2][(int)(37*j+i)];
        Gi1j = Hgain[fx2][(int)(37*j+i+1)];
        if ( j == 71 ) {    // doing this as maximum phi is 355 deg
            Gij1 = Hgain[fx2][(int)(i)];
            Gi1j1 = Hgain[fx2][(int)(i+1)];
        }
        else {
            Gij1 = Hgain[fx2][(int)(37*(j+1)+i)];
            Gi1j1 = Hgain[fx2][(int)(37*(j+1)+i+1)];
        }
        
        Gout2 = (1.-t)*(1.-u)*Gij + t*(1.-u)*Gi1j + t*u*Gi1j1 + (1.-t)*u*Gij1;  //Gain at nearest higher freq bin
    }
    
    else {
        cout<<"There is no antenna type : "<<ant_m<<" !!"<<endl;
        cout<<"Will return Gain = 0 !!"<<endl;
        Gout1 = 0.;
        Gout2 = 0.;
    }
    
    Gout = ((Gout2 - Gout1)/freq_width) * ( freq_scaled - (freq_init + fx1*freq_width) ) + Gout1; // get linear interpolation between two nearest freq bin.
    if ( Gout < 0. ) { // gain can not go below 0
    	Gout = 0.;
    }
    
    return Gout;
}



double Detector::GetAntPhase( double freq, double theta, double phi, int ant_m, double antenna_target_medium_n ) {

    // check that target index of refraction is sensible
    if(antenna_target_medium_n < 1.0) {
        throw runtime_error("Target medium index of refraction is invalid: " + to_string(antenna_target_medium_n));
    }
    
    // scale frequency according to ratio of media indices of refraction
    // if source medium n is a valid value scale the frequency, otherwise do not
    // NOTE: this function only support receiver antennas
    double freq_scaled = (antenna_source_medium_n >= 1)? freq * antenna_target_medium_n / antenna_source_medium_n : freq; 
    
    int i = (int)(theta/5.);
    int j = (int)(phi/5.);
    
    double thetai = 5.*( (int)(theta/5.) );
    double thetai1 = 5.*( (int)(theta/5.) + 1.);
    double phij = 5.*( (int)(phi/5.) );
    double phij1 = 5.*( (int)(phi/5.) + 1.);
    
    double t = (theta - thetai)/(thetai1 - thetai);
    double u = (phi - phij)/(phij1 - phij);
    
    
    // in case when freq is out of nec2 freq range. use nearest min/max freq bin value. 
    if ( freq_scaled < freq_init ) { 
        //cout<<"Frequency value is smaller than frequency range with phase."<<endl;
        //cout<<"Frequency value "<<freq<<" will be replaced to minimum frequency value "<<freq_init<<endl;
        freq_scaled = freq_init;
    }
    else if ( freq_scaled > (freq_init + freq_width*((double)freq_step - 1.) ) ) { 
        //cout<<"Frequency value is bigger than frequency range with phase."<<endl;
        //cout<<"Frequency value "<<freq<<" will be replaced to maximum frequency value "<< freq_init + freq_width*((double)freq_step-1.) - 0.01 <<endl;
        freq_scaled = freq_init + freq_width*((double)freq_step-1.) - 0.01;
    }
    
    
    int fx1 = (int)( (freq_scaled - freq_init)/freq_width );
    int fx2 = fx1 + 1;
    
    double Gij, Gi1j, Gij1, Gi1j1, Gout1, Gout2, Gout;
    
    if (ant_m == 0) {   // for V pol antenna!!

        Gij = Vphase[fx1][(int)(37*j+i)];
        Gi1j = Vphase[fx1][(int)(37*j+i+1)];
        if ( j == 71 ) {    // doing this as maximum phi is 355 deg
            Gij1 = Vphase[fx1][(int)(i)];
            Gi1j1 = Vphase[fx1][(int)(i+1)];
        }
        else {
            Gij1 = Vphase[fx1][(int)(37*(j+1)+i)];
            Gi1j1 = Vphase[fx1][(int)(37*(j+1)+i+1)];
        }
        
        Gout1 = (1.-t)*(1.-u)*Gij + t*(1.-u)*Gi1j + t*u*Gi1j1 + (1.-t)*u*Gij1;  //phase at nearest smaller freq bin
        
        Gij = Vphase[fx2][(int)(37*j+i)];
        Gi1j = Vphase[fx2][(int)(37*j+i+1)];
        if ( j == 71 ) {    // doing this as maximum phi is 355 deg
            Gij1 = Vphase[fx2][(int)(i)];
            Gi1j1 = Vphase[fx2][(int)(i+1)];
        }
        else {
            Gij1 = Vphase[fx2][(int)(37*(j+1)+i)];
            Gi1j1 = Vphase[fx2][(int)(37*(j+1)+i+1)];
        }
        
        Gout2 = (1.-t)*(1.-u)*Gij + t*(1.-u)*Gi1j + t*u*Gi1j1 + (1.-t)*u*Gij1;  //phase at nearest higher freq bin
        
    }
    
    else if (ant_m == 1) {   // for H pol antenna!!
        Gij = Hphase[fx1][(int)(37*j+i)];
        Gi1j = Hphase[fx1][(int)(37*j+i+1)];
        if ( j == 71 ) {
            Gij1 = Hphase[fx1][(int)(i)];
            Gi1j1 = Hphase[fx1][(int)(i+1)];
        }
        else {
            Gij1 = Hphase[fx1][(int)(37*(j+1)+i)];
            Gi1j1 = Hphase[fx1][(int)(37*(j+1)+i+1)];
        }
        
        Gout1 = (1.-t)*(1.-u)*Gij + t*(1.-u)*Gi1j + t*u*Gi1j1 + (1.-t)*u*Gij1;  //phase at nearest smaller freq bin
        
        Gij = Hphase[fx2][(int)(37*j+i)];
        Gi1j = Hphase[fx2][(int)(37*j+i+1)];
        if ( j == 71 ) {    // doing this as maximum phi is 355 deg
            Gij1 = Hphase[fx2][(int)(i)];
            Gi1j1 = Hphase[fx2][(int)(i+1)];
        }
        else {
            Gij1 = Hphase[fx2][(int)(37*(j+1)+i)];
            Gi1j1 = Hphase[fx2][(int)(37*(j+1)+i+1)];
        }
        
        Gout2 = (1.-t)*(1.-u)*Gij + t*(1.-u)*Gi1j + t*u*Gi1j1 + (1.-t)*u*Gij1;  //phase at nearest higher freq bin
    }
    
    else {
        cout<<"Will return phase = 0 !!"<<endl;
        Gout1 = 0.;
        Gout2 = 0.;
    }
    
    Gout = ((Gout2 - Gout1)/freq_width) * ( freq_scaled - (freq_init + fx1*freq_width) ) + Gout1; // get linear interpolation between two nearest freq bin.
    
    
    return Gout;
}


double Detector::GetGain_1D_OutZero( double freq, double theta, double phi, int ant_m, double antenna_target_medium_n, int string_number, int ant_number, bool useInTransmitterMode) {
    
    /*
    The purpose of this function is to interpolate the globally defined gain arrays (Vgain, VgainTop, Hgain, Txgain)
    to match the frequency binning dictated by NFOUR in the setup file. 
    */
    
    // check that target index of refraction is sensible
    if(antenna_target_medium_n < 1.0) {
        throw runtime_error("Target medium index of refraction is invalid: " + to_string(antenna_target_medium_n));
    }
   
    // get right index of refraction 
    double source_n;
    if(useInTransmitterMode) {
        source_n = Txantenna_source_medium_n;
    } 
    else {
        source_n = antenna_source_medium_n;
    }
    // scale frequency according to ratio of media indices of refraction
    // if source medium n is a valid value scale the frequency, otherwise do not
    double freq_scaled = (source_n >= 1)? freq * antenna_target_medium_n / source_n : freq; 
    
    //Initialize pointer to dynamically point to the gain for chosen antenna.  The structure of this pointer matches that of the global gain arrays defined in Detector.h.
    vector<vector<double> > *tempGain = nullptr;

    vector<double> * F;   
 
    //Assign local pointer to gain array specified in the function argument
    //VPol Rx
    if ( Detector_mode == 5 ){ // Phased Array mode
        if ( useInTransmitterMode ) {
            tempGain = &Txgain; // Transmitter mode
        }
        else if ( ant_m == 1 ) {
            tempGain = &Hgain; // PA Hpols
        }
        else {
            if ( string_number == 0 ) { 
                tempGain = &Vgain; // PA Vpols
            }
            else {
                if ( ant_number == 1 ) { 
                    tempGain = &VgainTop; // A5 Top VPols
                }
                else { 
                    tempGain = &Vgain; // A5 Bottom Vpols
                }
            }
        }
    }
    else { // Traditional Station mode
        //Tx
        if (useInTransmitterMode) { 
            tempGain = &Txgain;
        }
        else if (ant_m == 0) {
            if (ant_number == 0) { 
                tempGain = &Vgain;
            }
            else if (ant_number == 2) { 
                tempGain = &VgainTop;
            }
        }
        //HPol Rx
        else if (ant_m == 1) { 
            tempGain = &Hgain;
        }
        else { 
            throw runtime_error("In GetGain_1D_OutZero: No appropriate gain model for this simulation setup.");
        }
    }

    double thisFreq_init;
    double thisFreq_width;
    if(useInTransmitterMode) {
        F = &TxFreq;
        thisFreq_init = Tx_freq_init;
        thisFreq_width = Tx_freq_width;
    }
    else {
        F = &Freq;
        thisFreq_init = freq_init;
        thisFreq_width = freq_width;
    }  
  
    // check if angles range actually theta 0-180, phi 0-360
    int i = (int)( (theta+2.5)/5. );
    int j = (int)( (phi+2.5)/5. );

    if ( j == 72 ) { 
        j = 0;
    }

    int angle_bin = 37*j+i;

    // now just do linear interpolation at that angle
    double slope_1; // slope of init part

    double Gout;

    int bin = (int)( (freq_scaled - thisFreq_init) / thisFreq_width )+1;

     //Interpolation of tempGain
    slope_1 = (tempGain->at(1)[angle_bin] - tempGain->at(0)[angle_bin]) / (F->at(1) - F->at(0));

    // if freq is lower than freq_init
    if ( freq_scaled < thisFreq_init ) { 
        if (replicate2024_gain_extrap) { // REPLICATE_2024_GAIN_EXTRAP: linear extrapolation (pre-fad9044)
            Gout = slope_1 * (freq_scaled - F->at(0)) + tempGain->at(0)[angle_bin];
        }
        else {
            Gout = 0.;
        }
    }
    // if freq is higher than last freq
    else if ( freq_scaled > F->back() ) { 
        Gout = 0.;
    }
    // if freq is exactly the last freq
    else if (freq_scaled == F->back()) {
        Gout = tempGain->at(F->size()-1)[angle_bin];
    }
    else { 
        Gout = tempGain->at(bin-1)[angle_bin] + (freq_scaled-F->at(bin-1))*(tempGain->at(bin)[angle_bin]-tempGain->at(bin-1)[angle_bin])/(F->at(bin)-F->at(bin-1));
    }   
 
    if ( Gout < 0. ) { // gain can not go below 0
    	Gout = 0.;
    }

    return Gout;
}

//Creating function to interpolate antenna impedance to frequency binning.
double Detector::GetImpedance( double freq, int ant_m, int ant_number, bool useInTransmitterMode ) {

    //Initialize pointer to dynamically point to the impedance for the chosen antenna.
    vector<double> *tempImpedance = nullptr;
    //Tx
    if (useInTransmitterMode) { 
        tempImpedance = &RealImpedanceTx;
    }
    //VPol Rx
    else if (ant_m == 0) { 
        tempImpedance = &RealImpedanceV;
    }
    //HPol Rx
    else if (ant_m == 1) { 
        tempImpedance = &RealImpedanceH;
    }
    else { 
        throw runtime_error("In GetImpedance: No appropriate impedance model for this simulation setup.");
    }  
 
    vector<double> * F = &impFreq;   
    double thisFreq_init = F->at(0);
    double thisFreq_width = F->at(1) - F->at(0);
    int thisFreq_step = (int)F->size();
    
    //The following is a simplified form of the interpolation used in GetGain_1D_OutZero, where we only interpolate over freuqnecy bins and ignore angle bins.
    double slope_1; // slope of init part

    double ZOut;

    int bin = (int)( (freq - thisFreq_init) / thisFreq_width )+1;

     //Interpolation of tempGain
    slope_1 = (tempImpedance->at(1) - tempImpedance->at(0)) / (F->at(1) - F->at(0));

    // if freq is lower than freq_init
    if ( freq < thisFreq_init ) { 
        ZOut = slope_1 * (freq - F->at(0)) + tempImpedance->at(0);
    }
    // if freq is higher than last freq
    else if ( freq > F->back() ) { 
        ZOut = 0.;
    }
    else { 
        ZOut = tempImpedance->at(bin-1) + (freq - F->at(bin-1))*(tempImpedance->at(bin)-tempImpedance->at(bin-1))/(F->at(bin) - F->at(bin-1));
    }    

    if ( ZOut < 0. ) { // impedance can not go below 0
    	ZOut = 0.;
    }

    return ZOut;
}


double Detector::GetAntPhase_1D( double freq, double theta, double phi, int ant_m, double antenna_target_medium_n, bool useInTransmitterMode ) {
    
    // check that target index of refraction is sensible
    if(antenna_target_medium_n < 1.0) {
        throw runtime_error("Target medium index of refraction is invalid: " + to_string(antenna_target_medium_n));
    }
    
    // get right index of refraction 
    double source_n;
    if(useInTransmitterMode) {
        source_n = Txantenna_source_medium_n;
    } 
    else {
        source_n = antenna_source_medium_n;
    }
    // scale frequency according to ratio of media indices of refraction
    // if source medium n is a valid value scale the frequency, otherwise do not
    double freq_scaled = (source_n >= 1)? freq * antenna_target_medium_n / source_n : freq; 
    
    //Creating tempPhase array to make this function more dynamic for Rx and Tx mode.
    vector<vector<double> > *tempPhase = nullptr;
    vector<double> * F;   
 
    //Tx
    if (useInTransmitterMode) { 
        tempPhase = &Txphase;
    }
    //VPol Rx
    else if (ant_m == 0) { 
        tempPhase = &Vphase;
    }
    //HPol Rx
    else if (ant_m == 1) { 
        tempPhase = &Hphase;
    }
    else {
        throw runtime_error("In GetAntPhase_1D: No appropriate gain model for this simulation setup.");
    }    

    double thisFreq_init;
    double thisFreq_width;
    int thisFreq_step;
    if(useInTransmitterMode) {
        F = &TxFreq;
        thisFreq_init = Tx_freq_init;
        thisFreq_width = Tx_freq_width;
    }
    else {
        F = &Freq;
        thisFreq_init = freq_init;
        thisFreq_width = freq_width;
    }
    thisFreq_step = (int)F->size();  

    // check if angles range actually theta 0-180, phi 0-360
    int i = (int)( (theta+2.5)/5. );
    int j = (int)( (phi+2.5)/5. );

    if ( j == 72 ) { 
        j = 0;
    }

    int angle_bin = 37*j+i;

    // now just do linear interpolation at that angle
    //

    double slope_1, slope_2; // slope of init, final part
    double slope_t1, slope_t2; // slope of pre, after the freq bin

    double phase;

    int bin = (int)( (freq_scaled - thisFreq_init) / thisFreq_width )+1;

    slope_1 = ((*tempPhase)[1][angle_bin] - (*tempPhase)[0][angle_bin]) / (F->at(1) - F->at(0));
    slope_2 = ((*tempPhase)[thisFreq_step-1][angle_bin] - (*tempPhase)[thisFreq_step-2][angle_bin]) / (F->at(thisFreq_step-1) - F->at(thisFreq_step-2));


    // if freq is lower than freq_init
    if ( freq_scaled < thisFreq_init ) {

        phase = slope_1 * (freq_scaled - F->at(0)) + (*tempPhase)[0][angle_bin];

        if ( phase > 180. ) {
            while ( phase > 180. ) { 
                phase = phase - 360.;
            }
        }
        else if ( phase < -180. ) {
            while ( phase < -180. ) { 
                phase = phase + 360.;
            }
        }
    }
    // if freq is higher than last freq
    else if ( freq_scaled > F->back() ) {

        phase = slope_2 * (freq_scaled - F->back()) + (*tempPhase)[thisFreq_step-1][angle_bin];

        if ( phase > 180. ) {
            while ( phase > 180. ) { 
                phase = phase - 360.;
            }
        }
        else if ( phase < -180. ) {
            while ( phase < -180. ) { 
                phase = phase + 360.;
            }
        }
    }
    // if freq is exactly last freq
    else if ( freq_scaled == F->back() ) {
        phase = (*tempPhase)[F->size()-1][angle_bin];
        
        if ( phase > 180. ) {
            while ( phase > 180. ) { 
                phase = phase - 360.;
            }
        }
        else if ( phase < -180. ) {
            while ( phase < -180. ) { 
                phase = phase + 360.;
            }
        }
    }
    else {

        // not at the first two bins
        if ( bin<thisFreq_step-1 && bin>1 ) {

            slope_t1 = ((*tempPhase)[bin-1][angle_bin] - (*tempPhase)[bin-2][angle_bin]) / (F->at(bin-1) - F->at(bin-2));
            slope_t2 = ((*tempPhase)[bin+1][angle_bin] - (*tempPhase)[bin][angle_bin]) / (F->at(bin+1) - F->at(bin));

            // down going case
            if ( slope_t1 * slope_t2 > 0. && (*tempPhase)[bin][angle_bin] - (*tempPhase)[bin-1][angle_bin] > 180. ) { 
                phase = (*tempPhase)[bin-1][angle_bin] + (freq_scaled - F->at(bin-1))*((*tempPhase)[bin][angle_bin]-360.-(*tempPhase)[bin-1][angle_bin])/(F->at(bin) - F->at(bin-1));
            }
            // up going case
            else if ( slope_t1 * slope_t2 > 0. && (*tempPhase)[bin][angle_bin] - (*tempPhase)[bin-1][angle_bin] < -180. ) { 
                phase = (*tempPhase)[bin-1][angle_bin] + (freq_scaled - F->at(bin-1))*((*tempPhase)[bin][angle_bin]+360.-(*tempPhase)[bin-1][angle_bin])/(F->at(bin) - F->at(bin-1));
            }
            // neither case
            else { 
                phase = (*tempPhase)[bin-1][angle_bin] + (freq_scaled - F->at(bin-1))*((*tempPhase)[bin][angle_bin]-(*tempPhase)[bin-1][angle_bin])/(F->at(bin) - F->at(bin-1));
            }          

            // if outside the range, put inside
            if ( phase > 180. ) {
                while ( phase > 180. ) { 
                    phase = phase - 360.;
                }
            }
            else if ( phase < -180. ) {
                while ( phase < -180. ) { 
                    phase = phase + 360.;
                }
            }

        }// not first two bins
        else { 
            phase = (*tempPhase)[bin-1][angle_bin] + (freq_scaled - F->at(bin-1))*((*tempPhase)[bin][angle_bin]-(*tempPhase)[bin-1][angle_bin])/(F->at(bin) - F->at(bin-1));
        }
    
        // if outside the range, put inside
        if ( phase > 180. ) {
            while ( phase > 180. ) { 
                phase = phase - 360.;
            }
        }
        else if ( phase < -180. ) {
            while ( phase < -180. ) { 
                phase = phase + 360.;
            }
        }

    } // not outside the Freq[] range

    return phase;
}

// set outside value as 0
double Detector::GetFilterGain_1D_OutZero( double freq ) {

    double slope_1; // slope of init part
    double Gout;

    int bin = (int)( (freq - freq_init) / freq_width )+1;

    slope_1 = (FilterGain[1] - FilterGain[0]) / (Freq[1] - Freq[0]);

    // if freq is lower than freq_init
    if ( freq < freq_init ) { 
        Gout = slope_1 * (freq - Freq[0]) + FilterGain[0];
    }
    // if freq is higher than last freq
    else if ( freq > Freq[freq_step-1] ) { 
        Gout = 0.;
    }
    // if freq is exactly the last freq
    else if ( freq == Freq.back() ) {
        Gout = FilterGain[Freq.size()-1];
    }
    else { 
        Gout = FilterGain[bin-1] + (freq-Freq[bin-1])*(FilterGain[bin]-FilterGain[bin-1])/(Freq[bin]-Freq[bin-1]);
    }   
 
    return Gout;
}

// set outside value as 0
double Detector::GetPreampGain_1D_OutZero( double freq ) {

    double slope_1; // slope of init part
    double Gout;

    int bin = (int)( (freq - freq_init) / freq_width )+1;


    slope_1 = (PreampGain[1] - PreampGain[0]) / (Freq[1] - Freq[0]);


    // if freq is lower than freq_init
    if ( freq < freq_init ) { 
        Gout = slope_1 * (freq - Freq[0]) + PreampGain[0];
    }
    // if freq is higher than last freq
    else if ( freq > Freq[freq_step-1] ) { 
        Gout = 0.;
    }
    // if freq is exactly the last freq
    else if ( freq == Freq.back() ) {
        Gout = PreampGain[Freq.size()-1];
    }
    else { 
        Gout = PreampGain[bin-1] + (freq-Freq[bin-1])*(PreampGain[bin]-PreampGain[bin-1])/(Freq[bin]-Freq[bin-1]);
    }

    return Gout;
}

// set outside value as 0
double Detector::GetFOAMGain_1D_OutZero( double freq ) {

    double slope_1; // slope of init part
    double Gout;

    int bin = (int)( (freq - freq_init) / freq_width )+1;

    slope_1 = (FOAMGain[1] - FOAMGain[0]) / (Freq[1] - Freq[0]);

    // if freq is lower than freq_init
    if ( freq < freq_init ) { 
        Gout = slope_1 * (freq - Freq[0]) + FOAMGain[0];
    }
    // if freq is higher than last freq
    else if ( freq > Freq[freq_step-1] ) { 
        Gout = 0.;
    }
    // if freq is exactly the last freq
    else if ( freq == Freq.back() ) {
        Gout = FOAMGain[Freq.size()-1];
    }
    else { 
        Gout = FOAMGain[bin-1] + (freq-Freq[bin-1])*(FOAMGain[bin]-FOAMGain[bin-1])/(Freq[bin]-Freq[bin-1]);
    }

    return Gout;
}

// set outside value as 0
double Detector::GetElectGain_1D_OutZero( double freq, int gain_ch_no) {
 
    double slope_1; // slope of init part
    double Gout;

    int bin = (int)( (freq - freq_init) / freq_width )+1;

    slope_1 = (ElectGain[gain_ch_no][1] - ElectGain[gain_ch_no][0]) / (Freq[1] - Freq[0]);


    // if freq is lower than freq_init
    if ( bin < 1) { 
        Gout = 0.;
    }
    // if freq is higher than last freq
    else if ( bin > freq_step -1 ) {
        Gout = 0.;
    }
    // if freq is exactly the last freq
    else if ( freq == Freq.back() ) {
        Gout = ElectGain[gain_ch_no][Freq.size()-1];
    }
    else { 
        Gout = ElectGain[gain_ch_no][bin-1] + (freq-Freq[bin-1])*(ElectGain[gain_ch_no][bin]-ElectGain[gain_ch_no][bin-1])/(Freq[bin]-Freq[bin-1]);
    }   
 
    return Gout;
}



// set outside value as 0
double Detector::GetElectPhase_1D( double freq, int gain_ch_no ) {

    double slope_1, slope_2; // slope of init, final part
    double slope_t1, slope_t2; // slope of pre, after the freq bin
    double phase;

    int bin = (int)( (freq - freq_init) / freq_width )+1;

    // ElectPhase are in rad (not deg)
    slope_1 = (ElectPhase[gain_ch_no][1] - ElectPhase[gain_ch_no][0]) / (Freq[1] - Freq[0]);
    slope_2 = (ElectPhase[gain_ch_no][freq_step-1] - ElectPhase[gain_ch_no][freq_step-2]) / (Freq[freq_step-1] - Freq[freq_step-2]);

    // if freq is lower than freq_init
    if ( bin < 1 ){

        phase = slope_1 * (freq - Freq[0]) + ElectPhase[gain_ch_no][0];

        if ( phase > PI ) {
            while ( phase > PI ) { 
                phase = phase - 2*PI;
            }
        }
        else if ( phase < -PI ) {
            while ( phase < -PI ) { 
                phase = phase + 2*PI;
            }
        }
    }
    // if freq is higher than last freq
    else if ( bin > freq_step-1){

        phase = slope_2 * (freq - Freq[freq_step-1]) + ElectPhase[gain_ch_no][freq_step-1];

        if ( phase > PI ) {
            while ( phase > PI ) { 
                phase = phase - 2*PI;
            }
        }
        else if ( phase < -PI ) {
            while ( phase < -PI ) { 
                phase = phase + 2*PI;
            }
        }
    }
    // if freq is exactly the last freq
    else if ( freq == Freq.back() ) {
        phase = ElectPhase[gain_ch_no][Freq.size()-1];
        
        if ( phase > PI ) {
            while ( phase > PI ) { 
                phase = phase - 2*PI;
            }
        }
        else if ( phase < -PI ) {
            while ( phase < -PI ) { 
                phase = phase + 2*PI;
            }
        }
    }
    else {

        // not at the first two bins
        if ( bin<freq_step-1 && bin>1 ) {

            slope_t1 = (ElectPhase[gain_ch_no][bin-1] - ElectPhase[gain_ch_no][bin-2]) / (Freq[bin-1] - Freq[bin-2]);
            slope_t2 = (ElectPhase[gain_ch_no][bin+1] - ElectPhase[gain_ch_no][bin]) / (Freq[bin+1] - Freq[bin]);

            // down going case
            if ( slope_t1 * slope_t2 > 0. && ElectPhase[gain_ch_no][bin] - ElectPhase[gain_ch_no][bin-1] > PI ) { 
                phase = ElectPhase[gain_ch_no][bin-1] + (freq-Freq[bin-1])*(ElectPhase[gain_ch_no][bin]-2*PI-ElectPhase[gain_ch_no][bin-1])/(Freq[bin]-Freq[bin-1]);
            }
            // up going case
            else if ( slope_t1 * slope_t2 > 0. && ElectPhase[gain_ch_no][bin] - ElectPhase[gain_ch_no][bin-1] < -PI ) { 
                phase = ElectPhase[gain_ch_no][bin-1] + (freq-Freq[bin-1])*(ElectPhase[gain_ch_no][bin]+2*PI-ElectPhase[gain_ch_no][bin-1])/(Freq[bin]-Freq[bin-1]);
            }
            // neither case
            else { 
                phase = ElectPhase[gain_ch_no][bin-1] + (freq-Freq[bin-1])*(ElectPhase[gain_ch_no][bin]-ElectPhase[gain_ch_no][bin-1])/(Freq[bin]-Freq[bin-1]);
            }

            // if outside the range, put inside
            if ( phase > PI ) {
                while ( phase > PI ) { 
                    phase = phase - 2*PI;
                }
            }
            else if ( phase < -PI ) {
                while ( phase < -PI ) { 
                    phase = phase + 2*PI;
                }
            }

        }// not first two bins
        else {
            phase = ElectPhase[gain_ch_no][bin-1] + (freq-Freq[bin-1])*(ElectPhase[gain_ch_no][bin]-ElectPhase[gain_ch_no][bin-1])/(Freq[bin]-Freq[bin-1]);
        }

        // if outside the range, put inside
        if ( phase > PI ) {
            while ( phase > PI ) { 
                phase = phase - 2*PI;
            }
        }
        else if ( phase < -PI ) {
            while ( phase < -PI ) { 
                phase = phase + 2*PI;
            }
        }

    } // not outside the Freq[] range

    return phase;
}

double Antenna::GetG(Detector *D, double freq, double theta, double phi, double target_n) {
    
    return D->GetGain(freq, theta, phi, type, orient, target_n);
}

double Surface_antenna::GetG(Detector *D, double freq, double theta, double phi, double target_n) {
    
    return D->GetGain(freq, theta, phi, type, orient, target_n);
}

inline void Detector::FlattoEarth_ARA(IceModel *icesurface) {
    
    double Dist = 0.;   //for sqrt(x^2 + y^2)
    double R1 = icesurface->Surface(0.,0.); // from core of earth to surface at theta, phi = 0.
    double theta_tmp;
    double phi_tmp;
    
    // stations
    // stations, strings, and borehole antennas use geoid surface !!
    for (int i=0; i < stations.size(); i++) {
        
        Dist = sqrt( pow(stations[i].GetX(),2) + pow(stations[i].GetY(),2) );
        theta_tmp = Dist/R1;
        phi_tmp = atan2(stations[i].GetY(),stations[i].GetX());
        
        if (phi_tmp<0.) { 
            phi_tmp += 2.*PI;
        }
        
        // set theta, phi for stations.
        stations[i].SetThetaPhi(theta_tmp, phi_tmp);
        //set R for stations.
        stations[i].SetR( icesurface->Surface( stations[i].Lon(), stations[i].Lat()) );
        
        
        // strings
        for (int j=0; j < stations[i].strings.size(); j++) {
            Dist = sqrt( pow(stations[i].strings[j].GetX(),2) + pow(stations[i].strings[j].GetY(),2) );
            theta_tmp = Dist/R1;
            phi_tmp = atan2(stations[i].strings[j].GetY(),stations[i].strings[j].GetX());
            
            if (phi_tmp<0.) { 
                phi_tmp += 2.*PI;
            }
            
            stations[i].strings[j].SetThetaPhi(theta_tmp, phi_tmp);
            // string Vector points the position where string meets the ice surface!
            stations[i].strings[j].SetR( icesurface->Surface( stations[i].strings[j].Lon(), stations[i].strings[j].Lat()) );
            
            // borehole antennas
            for (int k=0; k<stations[i].strings[j].antennas.size(); k++) { 
                stations[i].strings[j].antennas[k].SetRThetaPhi( stations[i].strings[j].R() + stations[i].strings[j].antennas[k].GetZ() , stations[i].strings[j].Theta(), stations[i].strings[j].Phi() );
            }
        }
        
        // surface antennas
        // surface antennas are on actual ice surface (not geoid surface)
        for (int l=0; l<params.number_of_surfaces_station; l++) {
            Dist = sqrt( pow(stations[i].surfaces[l].GetX(),2) + pow(stations[i].surfaces[l].GetY(),2) );
            theta_tmp = Dist/R1;
            phi_tmp = atan2(stations[i].surfaces[l].GetY(),stations[i].surfaces[l].GetX());
            
            if (phi_tmp<0.) { 
                phi_tmp += 2.*PI;
            }
            
            stations[i].surfaces[l].SetThetaPhi(theta_tmp, phi_tmp);
            stations[i].surfaces[l].SetR( icesurface->Surface( stations[i].surfaces[l].Lon(), stations[i].surfaces[l].Lat()) );
        }
    }
   
    return; 
}


inline void Detector::FlattoEarth_ARA_sharesurface(IceModel *icesurface) {    // each station share the lowest surface
    
    double Dist = 0.;   //for sqrt(x^2 + y^2)
    double R1 = icesurface->Surface(0.,0.); // from core of earth to surface at theta, phi = 0.
    double theta_tmp;
    double phi_tmp;
    
    double lowest_surface;  // lowest surface of the string among the station
    
    // stations
    // stations, strings, and borehole antennas use geoid surface !!
    for (int i=0; i<int(stations.size()); i++) {
        
        Dist = sqrt( pow(stations[i].GetX(),2) + pow(stations[i].GetY(),2) );
        theta_tmp = Dist/R1;
        phi_tmp = atan2(stations[i].GetY(),stations[i].GetX());
        
        if (phi_tmp<0.) { 
            phi_tmp += 2.*PI;
        }
        
        // set theta, phi for stations.
        stations[i].SetThetaPhi(theta_tmp, phi_tmp);
        //set R for stations.
        stations[i].SetR( icesurface->Surface( stations[i].Lon(), stations[i].Lat()) );
        
        lowest_surface = 1.E7;  // much bigger than the surface (approx radius of earth 6.E6)
        
        // strings
        for (int j=0; j<int(stations[i].strings.size()); j++) {
            Dist = sqrt( pow(stations[i].strings[j].GetX(),2) + pow(stations[i].strings[j].GetY(),2) );
            theta_tmp = Dist/R1;
            phi_tmp = atan2(stations[i].strings[j].GetY(),stations[i].strings[j].GetX());
            
            if (phi_tmp<0.) { 
                phi_tmp += 2.*PI;
            }
            
            stations[i].strings[j].SetThetaPhi(theta_tmp, phi_tmp);
            // string Vector points the position where string meets the ice surface!
            stations[i].strings[j].SetR( icesurface->Surface( stations[i].strings[j].Lon(), stations[i].strings[j].Lat()) );
            
            // find the lowest surface among strings in a station
            if ( lowest_surface > stations[i].strings[j].R() ) { 
                lowest_surface = stations[i].strings[j].R();
            }
        }
        
        // string loop again for borehole antennas
        for (int j=0; j<int(stations[i].strings.size()); j++) {
            // borehole antennas
            for (int k=0; k<int(stations[i].strings[j].antennas.size()); k++) { 
                stations[i].strings[j].antennas[k].SetRThetaPhi( lowest_surface + stations[i].strings[j].antennas[k].GetZ() , stations[i].strings[j].Theta(), stations[i].strings[j].Phi() );
            }
        } // end string loop for borehole antennas
        
        
        
        // surface antennas
        // surface antennas are on actual ice surface (not geoid surface)
        for (int l=0; l<int(stations[i].surfaces.size()); l++) {
            Dist = sqrt( pow(stations[i].surfaces[l].GetX(),2) + pow(stations[i].surfaces[l].GetY(),2) );
            theta_tmp = Dist/R1;
            phi_tmp = atan2(stations[i].surfaces[l].GetY(),stations[i].surfaces[l].GetX());
            
            if (phi_tmp<0.) { 
                phi_tmp += 2.*PI;
            }
            
            stations[i].surfaces[l].SetThetaPhi(theta_tmp, phi_tmp);
            stations[i].surfaces[l].SetR( icesurface->Surface( stations[i].surfaces[l].Lon(), stations[i].surfaces[l].Lat()) );
        }
        
    } // end loop over stations
    
    for (int i = 0; i < int(stations.size()); i++){
        for (int j = 0; j < int(stations[i].strings.size()); j++){
            for (int k = 0; k < int(stations[i].strings[j].antennas.size()); k++){
                cout << "Sharesurface: " 
                     << i << " : " 
                     << j << " : " 
                     << k << " : " 
                     << stations[i].strings[j].antennas[k].GetX() << " : " 
                     << stations[i].strings[j].antennas[k].GetY() << " : " 
                     << stations[i].strings[j].antennas[k].GetZ() << " : " 
                     << endl;
            }
        }
    }
    
    return; 
}

inline void Detector::AddAdditional_Depth(Settings *settings1) {    // each station share the lowest surface
    
    if (settings1->ADDITIONAL_DEPTH_ON == 1) {
        // stations
        for (int i=0; i<int(stations.size()); i++) {
            // strings
            for (int j=0; j<int(stations[i].strings.size()); j++) {
                // antennas
                for (int k = 0; k < int(stations[i].strings[j].antennas.size()); k++) {
                    stations[i].strings[j].antennas[k].SetZ( stations[i].strings[j].antennas[k].GetZ() - settings1->ADDITIONAL_DEPTH );
                }
            }
        }
    }

    return;
}


inline void Detector::ReadFilter(string filename, Settings *settings1) {    // will return gain (dB) with same freq bin with antenna gain
    
    ifstream Filter( filename.c_str() );
    
    string line;
    
    vector <double> xfreq_tmp;
    vector <double> ygain_tmp;
    
    if ( Filter.is_open() ) {
        while (getline (Filter, line)) {
      
            if(line.empty()) {
                continue;
            }           
 
            xfreq_tmp.push_back( atof( line.substr(0, line.find_first_of(",")).c_str() ) );
            ygain_tmp.push_back( atof( line.substr(line.find_first_of(",") + 1).c_str() ) );
            
        }
        Filter.close();
    }
    else {
        cout<<"Filter file can not opened!!"<<endl;
    }   

    const int N = (int)xfreq_tmp.size();
    if (N < 2 || (int)ygain_tmp.size() != N) {
        throw runtime_error("Filter gain file has insufficient/mismatched rows: " + filename);
    }
 
    vector<double> xfreq = xfreq_tmp;
    vector<double> ygain = ygain_tmp;  // need array for Tools::SimpleLinearInterpolation
    vector<double> xfreq_databin(settings1->DATA_BIN_SIZE/2);   // array for FFT freq bin
    vector<double> ygain_databin(settings1->DATA_BIN_SIZE/2);   // array for gain in FFT bin
    double df_fft;
    
    df_fft = 1./ ( (double)(settings1->DATA_BIN_SIZE) * settings1->TIMESTEP );
    
    for (int i=0;i<settings1->DATA_BIN_SIZE/2;i++) {     // this one is for DATA_BIN_SIZE
        xfreq_databin[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
    }    

    // Tools::SimpleLinearInterpolation will return Filter array (in dB)
    FilterGain.resize(freq_step);
    Tools::SimpleLinearInterpolation( N, xfreq.data(), ygain.data(), freq_step, Freq.data(), FilterGain.data() );
    
    Tools::SimpleLinearInterpolation( N, xfreq.data(), ygain.data(), settings1->DATA_BIN_SIZE/2, xfreq_databin.data(), ygain_databin.data() );
    
    for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) { 
        FilterGain_databin.push_back( ygain_databin[i] );
    }
    
    // for NFOUR/2 t domain array
    vector<double> xfreq_NFOUR(settings1->NFOUR/4+1);   // array for FFT freq bin
    vector<double> ygain_NFOUR(settings1->NFOUR/4+1);   // array for gain in FFT bin
    
    df_fft = 1./ ( (double)(settings1->NFOUR/2) * settings1->TIMESTEP );

    for (int i=0;i<settings1->NFOUR/4+1;i++) {     // this one is for DATA_BIN_SIZE
        xfreq_NFOUR[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
    }

    Tools::SimpleLinearInterpolation( N, xfreq.data(), ygain.data(), settings1->NFOUR/4+1, xfreq_NFOUR.data(), ygain_NFOUR.data() );
    
    for (int i=0;i<settings1->NFOUR/4+1;i++) { 
        FilterGain_NFOUR.push_back( ygain_NFOUR[i] );
    }
   
    return; 
}


void Detector::ReadFilter_New(Settings *settings1) {    // will return gain (dB) with same freq bin with antenna gain

    // Number of bins for FFTs
    int n_bins = settings1->DATA_BIN_SIZE / 2;

    // We can use FilterGain array as a original array
    std::vector<double> xfreq_databin(n_bins);   // vector for FFT freq bin
    std::vector<double> ygain_databin(n_bins);   // vector for gain in FFT bin
    double df_fft;
    
    df_fft = 1./ ( (double)(settings1->DATA_BIN_SIZE) * settings1->TIMESTEP );

    for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) {     // this one is for DATA_BIN_SIZE
        xfreq_databin[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
    }

    Tools::SimpleLinearInterpolation( freq_step, &Freq[0], FilterGain.data(), settings1->DATA_BIN_SIZE/2, xfreq_databin.data(), ygain_databin.data() );
        
    FilterGain_databin.clear();
    
    for (int i=0;i<settings1->DATA_BIN_SIZE/2;i++) { 
        FilterGain_databin.push_back( ygain_databin[i] );
    }

    return;
}


inline void Detector::ReadPreamp(string filename, Settings *settings1) {    // will return gain (dB) with same freq bin with antenna gain
    
    ifstream Preampgain( filename.c_str() );
    
    string line;
    
    vector <double> xfreq_tmp;
    vector <double> ygain_tmp;
    
    if ( Preampgain.is_open() ) {
        while ( getline (Preampgain, line)) {

            if(line.empty()) {
                continue;
            }        
    
            xfreq_tmp.push_back( atof( line.substr(0, line.find_first_of(",")).c_str() ) );
            ygain_tmp.push_back( atof( line.substr(line.find_first_of(",") + 1).c_str() ) );
            
        }
        Preampgain.close();
    }
    else { 
        cout<<"Preamgain file can not opened!!"<<endl;
    }    

    const int N = (int)xfreq_tmp.size();
    if (N < 2 || (int)ygain_tmp.size() != N) {
        throw runtime_error("Preamp gain file has insufficient/mismatched rows: " + filename);
    }
  
    vector<double> xfreq = xfreq_tmp;
    vector<double> ygain = ygain_tmp;  // need array for Tools::SimpleLinearInterpolation
    vector<double> xfreq_databin(settings1->DATA_BIN_SIZE/2);   // array for FFT freq bin
    vector<double> ygain_databin(settings1->DATA_BIN_SIZE/2);   // array for gain in FFT bin
    double df_fft;
    
    df_fft = 1./ ( (double)(settings1->DATA_BIN_SIZE) * settings1->TIMESTEP );
    
    for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) {     // this one is for DATA_BIN_SIZE
        xfreq_databin[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
    }    

    // Tools::SimpleLinearInterpolation will return Preampgain array (in dB)
    PreampGain.resize(freq_step);
    Tools::SimpleLinearInterpolation( N, xfreq.data(), ygain.data(), freq_step, Freq.data(), PreampGain.data() );
    
    Tools::SimpleLinearInterpolation( N, xfreq.data(), ygain.data(), settings1->DATA_BIN_SIZE/2, xfreq_databin.data(), ygain_databin.data() );
    
    for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) { 
        PreampGain_databin.push_back( ygain_databin[i] );
    }
    
    // for NFOUR/2 t domain array
    vector<double> xfreq_NFOUR(settings1->NFOUR/4+1);   // array for FFT freq bin
    vector<double> ygain_NFOUR(settings1->NFOUR/4+1);   // array for gain in FFT bin
    
    df_fft = 1./ ( (double)(settings1->NFOUR/2) * settings1->TIMESTEP );

    for (int i=0; i<settings1->NFOUR/4+1; i++) {     // this one is for DATA_BIN_SIZE
        xfreq_NFOUR[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
    }

    Tools::SimpleLinearInterpolation( N, xfreq.data(), ygain.data(), settings1->NFOUR/4+1, xfreq_NFOUR.data(), ygain_NFOUR.data() );
    
    for (int i=0; i<settings1->NFOUR/4+1; i++) { 
        PreampGain_NFOUR.push_back( ygain_NFOUR[i] );
    }
    
    return; 
}

void Detector::ReadPreamp_New(Settings *settings1) {    // will return gain (dB) with same freq bin with antenna gain

    // Number of bins for FFTs
    int n_bins = settings1->DATA_BIN_SIZE / 2;

    // We can use FilterGain array as a original array

    std::vector<double> xfreq_databin(n_bins);   // vector for FFT freq bin
    std::vector<double> ygain_databin(n_bins);    // vector for gain in FFT bin
    double df_fft;
    
    df_fft = 1./ ( (double)(settings1->DATA_BIN_SIZE) * settings1->TIMESTEP );

    for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) {     // this one is for DATA_BIN_SIZE
        xfreq_databin[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
    }

    Tools::SimpleLinearInterpolation( freq_step, Freq.data(), PreampGain.data(), settings1->DATA_BIN_SIZE/2, xfreq_databin.data(), ygain_databin.data() );
        
    PreampGain_databin.clear();
    
    for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) { 
        PreampGain_databin.push_back( ygain_databin[i] );
    }

    return;
}

inline void Detector::ReadFOAM(string filename, Settings *settings1) {    // will return gain (dB) with same freq bin with antenna gain
    
    ifstream FOAMgain( filename.c_str() );
    
    string line;
    
    vector <double> xfreq_tmp;
    vector <double> ygain_tmp;
    
    if ( FOAMgain.is_open() ) {
        while (getline (FOAMgain, line)) {
            
            if(line.empty()) {
                continue;
            }
            xfreq_tmp.push_back( atof( line.substr(0, line.find_first_of(",")).c_str() ) );
            ygain_tmp.push_back( atof( line.substr(line.find_first_of(",") + 1).c_str() ) );
            
        }
        FOAMgain.close();
    }
    else { 
        cout<<"Preamgain file can not opened!!"<<endl;
    }    

    const int N = (int)xfreq_tmp.size();
    if (N < 2 || (int)ygain_tmp.size() != N) {
        throw runtime_error("FOAM gain file has insufficient/mismatched rows: " + filename);
    }

    vector<double> xfreq = xfreq_tmp;
    vector<double> ygain = ygain_tmp;  // need array for Tools::SimpleLinearInterpolation
    vector<double> xfreq_databin(settings1->DATA_BIN_SIZE/2);   // array for FFT freq bin
    vector<double> ygain_databin(settings1->DATA_BIN_SIZE/2);   // array for gain in FFT bin
    double df_fft;
    
    df_fft = 1./ ( (double)(settings1->DATA_BIN_SIZE) * settings1->TIMESTEP );
    
    for (int i=0;i<settings1->DATA_BIN_SIZE/2;i++) {     // this one is for DATA_BIN_SIZE
        xfreq_databin[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
    }   
 
    // Tools::SimpleLinearInterpolation will return FOAMgain array (in dB)
    FOAMGain.resize(freq_step);
    Tools::SimpleLinearInterpolation( N, xfreq.data(), ygain.data(), freq_step, Freq.data(), FOAMGain.data() );
    
    Tools::SimpleLinearInterpolation( N, xfreq.data(), ygain.data(), settings1->DATA_BIN_SIZE/2, xfreq_databin.data(), ygain_databin.data() );
    
    for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) { 
        FOAMGain_databin.push_back( ygain_databin[i] );
    }

    // for NFOUR/2 t domain array
    vector<double> xfreq_NFOUR(settings1->NFOUR/4+1);   // array for FFT freq bin
    vector<double> ygain_NFOUR(settings1->NFOUR/4+1);   // array for gain in FFT bin
    
    df_fft = 1./ ( (double)(settings1->NFOUR/2) * settings1->TIMESTEP );

    for (int i=0; i<settings1->NFOUR/4+1; i++) {    // this one is for DATA_BIN_SIZE
        xfreq_NFOUR[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
    }

    Tools::SimpleLinearInterpolation( N, xfreq.data(), ygain.data(), settings1->NFOUR/4+1, xfreq_NFOUR.data(), ygain_NFOUR.data() );
    
    for (int i=0; i<settings1->NFOUR/4+1; i++) { 
        FOAMGain_NFOUR.push_back( ygain_NFOUR[i] );
    }

    return;
}

void Detector::ReadNoiseFigure(string filename, Settings *settings1)
{
    ifstream nfFile( filename.c_str() );
    
    string line;
    int N=0;
    vector< vector<double> > all_chNF;
    vector <double> xfreq_tmp;
    vector <double> yNF_tmp;
    
    if ( nfFile.is_open() ) {
        while (nfFile.good() ) {
            
            getline (nfFile, line);

            istringstream iss(line);

            while( iss )
            {
                string sub;
                iss >> sub;
                yNF_tmp.push_back( atof(sub.c_str()) );
            }

            all_chNF.push_back( yNF_tmp );
            yNF_tmp.clear();
                    
            N++;
        }
        nfFile.close();
    }
    else { 
        cout<<"Noise Figure file can not be opened!!"<<endl;
    }     

    vector<double> xfreq(N);  // need array for Tools::SimpleLinearInterpolation
    vector<double> NoiseFig(N);

    int ch_no = 16;// all_chNF[1].size()-2;
    
    NoiseFig_ch.assign(ch_no, std::vector<double>(freq_step));   

    vector<double> xfreq_databin(settings1->DATA_BIN_SIZE/2);   // array for FFT freq bin
    vector<double> NoiseFig_databin(settings1->DATA_BIN_SIZE/2);   // array for gain in FFT bin
    double df_fft;

 
    df_fft = 1./ ( (double)(settings1->DATA_BIN_SIZE) * settings1->TIMESTEP );
    cout<<"DATA_BIN_SIZE: "<<settings1->DATA_BIN_SIZE<<" TIMESTEP: "<<settings1->TIMESTEP<<" df_fft: "<<df_fft<<endl; 
    // now below are values that shared in all channels
    for (int i=0;i<N;i++) {  // copy values
        xfreq[i] = all_chNF[i][0];
    }

    cout<<"number of f bins: "<<settings1->DATA_BIN_SIZE/2<<endl;
    for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) {     // this one is for DATA_BIN_SIZE
        xfreq_databin[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
    }      

    // set vector array size to number of chs
    NoiseFig_databin_ch.resize(ch_no);
 
    // save frequency values we interpolate onto
    NoiseFig_freq = xfreq_databin;

    // now loop over channels and do interpolation
    for (int ch=0; ch<ch_no; ch++) {

        // copy fit values
        for (int i=0;i<N;i++) { 
            NoiseFig[i] = (all_chNF[i][ch+1]);
        }        

        // Tools::SimpleLinearInterpolation will return NoiseFig array (in dB)
        Tools::SimpleLinearInterpolation( N-1, xfreq.data(), NoiseFig.data(), freq_step, Freq.data(), NoiseFig_ch[ch].data() );
        Tools::SimpleLinearInterpolation( N-1, xfreq.data(), NoiseFig.data(), settings1->DATA_BIN_SIZE/2, xfreq_databin.data(), NoiseFig_databin.data() );
    
        for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) {
            NoiseFig_databin_ch[ch].push_back( NoiseFig_databin[i] );
        }
    }

    return;
}

// linearly interpolate noise figure for channel, returning 0 out of range
double Detector::GetNoiseFig_OutZero(int ch, double freq) {

  ch = ch%16; // to match the convention of Detector::GetNoiseFig_databin

  const int nFreq = (int)NoiseFig_freq.size();
  const double dfreq = NoiseFig_freq[1] - NoiseFig_freq[0]; 
  const int bin = (int)( (freq - NoiseFig_freq[0]) / dfreq )+1;

  if(freq == NoiseFig_freq[0])
    return NoiseFig_databin_ch[ch].front();
  
  if(freq == NoiseFig_freq.back())
    return NoiseFig_databin_ch[ch].back();
 
  if(bin <= 0 || bin >= nFreq)
    return 0;

  vector<double>* noiseFig = &NoiseFig_databin_ch[ch];

  const double m = (noiseFig->at(bin) - noiseFig->at(bin-1))/(NoiseFig_freq[bin] - NoiseFig_freq[bin-1]);
  const double b = noiseFig->at(bin-1); 
  
  return m*(freq - NoiseFig_freq[bin-1]) + b; 

}

// read-in amplifier noise figure for this station -- stored in linear units
void Detector::ReadAmplifierNoiseFigure(Settings *settings) {

  amplifierNoiseFig_ch.resize(16);

  const int detector = settings->DETECTOR;
  const int station = settings->DETECTOR_STATION;

  // select correct file to read-in
  string filename;
  if(detector == 4) { // ARA case

    if(station == 1) {
        filename = string(getenv("ARA_SIM_DIR"))+"/data/amplifierNoiseFigures/amplifierNoiseFigure_A1.csv";
    }
    else if(station == 2) {
        filename = string(getenv("ARA_SIM_DIR"))+"/data/amplifierNoiseFigures/amplifierNoiseFigure_A2.csv";
    }
    else if(station == 3) {
        filename = string(getenv("ARA_SIM_DIR"))+"/data/amplifierNoiseFigures/amplifierNoiseFigure_A3.csv";
    }
    else if(station == 4) {
        filename = string(getenv("ARA_SIM_DIR"))+"/data/amplifierNoiseFigures/amplifierNoiseFigure_A4.csv";
    }
    else if(station == 5) {
        filename = string(getenv("ARA_SIM_DIR"))+"/data/amplifierNoiseFigures/amplifierNoiseFigure_A5.csv";
    }
    else {
        throw runtime_error("Unsupported station for amplifier noise figure!");
    }  
    // REPLICATE_2024_NOISE_FIGURE: the 2024 files (A1 changed below ~145 MHz in d7e5238)
    filename = StationDataFile(filename.substr(filename.find("/data/") + 6), settings->REPLICATE_2024_NOISE_FIGURE > 0);

  }
  else if(detector == 5) { // PA case
      filename = string(getenv("ARA_SIM_DIR"))+"/data/amplifierNoiseFigures/amplifierNoiseFigure_PA.csv";
  }
  else {
      throw runtime_error("Unsupported detector setting for amplifier noise figure!");
  }

  // initialize vectors to store raw values
  vector<double> rawFreqs;
  vector< vector<double> > rawNf(16);

  // read-in noise figure data
  {
      ifstream noiseFigFile(filename);
      if(!noiseFigFile.is_open()) {
          throw runtime_error("Amplifier noise figure file cannot be opened: "+filename);
      }

      string line;
      while(getline(noiseFigFile, line)) {
      
          stringstream ss(line);
          if(line[0] == '#') { // comment, skip line
              continue;
          }

          // actually read the line
          string buff;
          vector<double> words;
          while(getline(ss, buff, ',')) {
              words.push_back(stof(buff));
              if(!std::isfinite(words.back())) {
                  throw runtime_error("Non-finite value found in amplifier noise file: "+filename);
              }
          }

          // check that things are looking okay
          if(words.size() != 17) {
              throw runtime_error("Amplifier noise figure file not properly formatted!");
          }
  
          // actually put data into data arrays
          rawFreqs.push_back(words[0]); // expected to be in MHz
          for(int chan = 0; chan < 16; ++chan) {
              rawNf[chan].push_back(words[chan+1]); // expected to be in linear units
          }  
      }
      noiseFigFile.close();
  } 
   
  // annoying but we need to give special treatment to A5 channels merged into the PA 
  if(detector == 5) {
      
      // define PA channels to be replaced
      vector<int> chans = {5, 10, 11, 12, 13, 14, 15};
      // define corresponding A5 RF channels  
      vector<int> srcChans = {7, 6, 3, 4, 0, 5, 1};
    
      if(chans.size() != srcChans.size()) {
          throw runtime_error("Mismatch in A5-PA channel mapping for amplifier noise!"); 
      }

      // read in the data 
      filename = string(getenv("ARA_SIM_DIR"))+"/data/amplifierNoiseFigures/amplifierNoiseFigure_A5.csv";    

      ifstream noiseFigFile(filename);
      if(!noiseFigFile.is_open()) {
          throw runtime_error("Amplifier noise figure file cannot be opened: "+filename);
      }

      int idx = 0; 
      string line;
      while(getline(noiseFigFile, line)) {
        
          stringstream ss(line);
          if(line[0] == '#') { // comment, skip line
              continue;
          }

          // actually read the line
          string buff;
          vector<double> words;
          while(getline(ss, buff, ',')) {
              words.push_back(stof(buff));
              if(!std::isfinite(words.back())) {
                  throw runtime_error("Non-finite value found in amplifier noise file: "+filename);
              }
          }

          // check that things are looking okay
          if(words.size() != 17) {
              throw runtime_error("Amplifier noise figure file not properly formatted!");
          }

          // check that the frequency binnings are aligned as expected -- could do an interpolation on PA binning
          // but let's save that for another day...
          if(words[0] != rawFreqs[idx]) {
              throw runtime_error("A5 and PA amplifier noise figures are not aligned properly!");
          }          

          // actually put data into data arrays
          for(unsigned int i = 0; i < chans.size(); ++i) { 
              
              const int paChan = chans[i];
              const int a5Chan = srcChans[i];      
        
              rawNf[paChan][idx] = words[a5Chan+1]; // replace PA noise figure by corresponding A5 noise figure

          }

          idx++;

      }
      noiseFigFile.close();

  }

  // set up the output frequency spacing for this event's specific DATA_BIN_SIZE 
  const double dt = settings->TIMESTEP; // seconds 
  const double df_fft = 1./ ( (double)(settings->DATA_BIN_SIZE) * dt ); // the frequency step
  const int nFreqs = settings->DATA_BIN_SIZE/2.;
  double interp_frequencies_databin[nFreqs];   // array for interpolated FFT frequencies
  for(int i=0; i < nFreqs; i++){
      // set the frequencies
      interp_frequencies_databin[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
  }

  // interpolate raw values onto the frequency spacing in use here 
  for(int chan = 0; chan < 16; ++chan) {

      const int nFreqsRaw = rawFreqs.size();

      amplifierNoiseFig_ch[chan].resize(nFreqs);   

      // interpolate onto requested frequencies 
      Tools::SimpleLinearInterpolation(nFreqsRaw, (double*)&rawFreqs[0], (double*)&rawNf[chan][0], 
                                       nFreqs, interp_frequencies_databin, (double*)&amplifierNoiseFig_ch[chan][0]); 

  }

  return;
}


void Detector::ReadFOAM_New(Settings *settings1) {    // will return gain (dB) with same freq bin with antenna gain

    // Number of bins for FFTs
    int n_bins = settings1->DATA_BIN_SIZE / 2;

    // We can use FilterGain array as a original array

    std::vector<double> xfreq_databin(n_bins);   // vector for FFT freq bin
    std::vector<double> ygain_databin(n_bins);  // vector for gain in FFT bin
    double df_fft;
    
    df_fft = 1./ ( (double)(settings1->DATA_BIN_SIZE) * settings1->TIMESTEP );

    for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) {     // this one is for DATA_BIN_SIZE
        xfreq_databin[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
    }

    Tools::SimpleLinearInterpolation( freq_step, Freq.data(), FOAMGain.data(), settings1->DATA_BIN_SIZE/2, xfreq_databin.data(), ygain_databin.data() );
        
    FOAMGain_databin.clear();
    
    for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) { 
        FOAMGain_databin.push_back( ygain_databin[i] );
    }

    return;
}

inline void Detector::ReadCalPulserWF(string filename, Settings *settings1 ) {    // will store calpulser waveform array
    
    ifstream CalPulWF( filename.c_str() );
    
    string line;
    
    int N=-1;
    
    CalPulserWF_ns.clear();
    CalPulserWF_V.clear();
    
    int firstread = 1;

    if ( CalPulWF.is_open() ) {
        while (CalPulWF.good() ) {

            // skip first two lines
            if ( firstread == 1 ) {
                getline (CalPulWF, line);
                getline (CalPulWF, line);
                firstread++;
            }
            
            getline (CalPulWF, line);
            CalPulserWF_ns.push_back( atof( line.substr(0, line.find_first_of(",")).c_str() ) );
            CalPulserWF_V.push_back( atof( line.substr(line.find_first_of(",") + 1).c_str() ) * settings1->CALPUL_AMP );
            
            N++;


        }
        CalPulWF.close();
    }
    
    else 
        cout<<"CalPulserWF file can not opened!!"<<endl;
    
    // remove last element
    CalPulserWF_ns.pop_back();
    CalPulserWF_V.pop_back();

    cout<<"done reading CalPulserWF file"<<endl;
    
    return;    
}

inline void Detector::ReadElectChain(string filename, Settings *settings1) {    // will return gain (dB) with same freq bin with antenna gain

    /*
    The main goal of this function is to store gain and phase values to be used. 
    This is update stores values for each channel in vectors.
    The first dimension is the number of channels (this is "number of channels")
    The second dimension is for the number of frequency bins (this is "number of frequency bins" long).
      

    This function has two main parts: (1) loading of gain/phase values from gainFile containing the gain model and 
    (2) interpolating these values to the frequency binning of "Freq" array having frequencies used in the simulation.  
    */

    //This is the beginning of PART 1: getting gain/phase and frequency values out of the gain model file

    // check if the gain file exists
    char errorMessage[400];
    struct stat buffer;

    bool gainFileExists = (stat(filename.c_str(), &buffer)==0);
    if (!gainFileExists){
        char errMsg[500];
        sprintf(errMsg, "Gain model file is not found (gain file exists %d) ", gainFileExists);
        sprintf(errMsg, "In situ gain model %s does not exist for this station and livetime configuration\n", filename.c_str());
        sprintf(errMsg, "To use standard electronics response set DETECTOR_STATION_LIVETIME_CONFIG=-1");
        throw runtime_error(errMsg);
    }

    ifstream gainFile(filename.c_str()); // open the file
    string line; // a dummy variable we can stream over

    // if the gain file exists, then make sure our user has formatted the file correctly
    // in particular, it means we really need to see the word "Frequency" as the first word in the header file
    string expected_first_column_header = "Frequency";
    if(gainFile.is_open()){
        while(gainFile.good()){
            getline(gainFile, line, ',');
            string first_header_entry = line.c_str();
            if (! (first_header_entry == expected_first_column_header)){
                sprintf(errorMessage, "The first word of the header line is '%s'. It was expected to be '%s'. Please double check file format!!", 
                                      first_header_entry.c_str(),
                                      expected_first_column_header.c_str());
                cout << "The gain filename is: " << filename << endl; 
                throw std::runtime_error(errorMessage);
            }
            else {
                // otherwise, the first header of the file is correct, and we can proceed
                break;
            }
        }
       
    }

    else{
        sprintf(errorMessage, "Gain model file did not open correctly.");
        cout << "The gain filename is: " << filename << endl; 
        throw std::runtime_error(errorMessage);	
    }

    // go back to the beginning of the file
    // we have already verified that the file exists, so no need to check again...
    gainFile.clear();
    gainFile.seekg(0, ios::beg);


    // second, figure out how many frequency bins are available
    int lineCount = 0;
    if(gainFile.is_open()){
        while(gainFile.peek()!=EOF){
            getline(gainFile, line);
            lineCount++;
        }
    }

    gainFile.clear(); // back to the beginning of the file again
    gainFile.seekg(0, ios::beg);
    int numFreqBins = lineCount - 1; // one row is dedicated to headers; number of freq bins is therefore # rows - 1

    //Set up containers to stream the csv file into.
    // vector of the frequencies
    std::vector<double> frequencies;
    frequencies.resize(numFreqBins); // resize to account for the number of frequency bins
    // Third, figure out how many columns we have.
    // This tells us how many channels we are reading in.
    // We expect 1 column for frequency, (N-1)/2 columns for gains, and (N-1)/2 columns for phases.
    // So there should be (((N-1)/2 + (N-1)/2 channels + 1 Frequency) - 1)/2= (N-1)/2 channels worth of commas.
    int numCommas = 0;
    int theLineNo = 0;
    if(gainFile.is_open()){
        while(gainFile.good()){
            if(theLineNo==0){
                getline(gainFile, line, '\n');
                std::string first_line = line.c_str();
                numCommas = int(std::count(first_line.begin(), first_line.end(), ','));
                theLineNo++;
            }
            else {
                break;
            }
        }
    }

    gainFile.clear(); // back to the beginning of the file again
    gainFile.seekg(0, ios::beg);

    // make sure the number of commas is even since we have gain+phase pairs per channel 
    if ( numCommas%2 == 1){
          sprintf(errorMessage,
                  "The number of columns in the gain file (disregarding the one for frequency) is not even. We need gain AND phase pairs per channel.");
          cout << "The gain filename is: " << filename << endl; 
          throw std::runtime_error(errorMessage);
    }
    else {  //we can continue
        gain_ch = numCommas/2; // also need to set this detector wide variable, 
                                  // which specifies how many channels for which we have separate gain models
    }  
  
    /*
        Fourth, we loop over the rows of the file again,
        and get the frequency values out, as well as the gain and phase values.
        First, setup two vector of vectors to hold the gain and phase values we stream in.
        The first dimension is for the number of channels (so this is "number of channels" long).
        The second dimension is for the number of frequency bins (so this is "number of frequency bins" long).
        (which goes first and which goes second is arbitrary; 
        the TestBed version does it in this order, so replicate here)
    */
    std::vector< std::vector <double> > gains;
    std::vector< std::vector <double> > phases;
    gains.resize(gain_ch); // resize to account for number of channels
    phases.resize(gain_ch); // resize to account for number of channels
    for(int iCh=0; iCh<gain_ch; iCh++){
        gains[iCh].resize(numFreqBins); // resize to account for number of freq bins
        phases[iCh].resize(numFreqBins); //resize to account for number of freq bins
    }

    theLineNo = 0; // reset this counter
    if (gainFile.is_open()){
        while(gainFile.peek()!=EOF){

            if(theLineNo == 0 ){
                // skip the first line (the header file)
                getline (gainFile, line);
                theLineNo++;
            }
            else{
                /*
                from the second line forward, read in the values
                the first column is the frequency
                the second, fourth, sixth, etc. column should be the gain values for the channels.
                the third, fifth, seventh, etc. column should be the phase values for the corresponding channel.
                so we need to loop over all the comma separated entries in the single line
                */

                // first, peel off the frequency
                int theFreqBin = theLineNo -1 ;
                getline(gainFile, line, ',');
                double temp_freq_val = atof(line.c_str()); // the frequency in MHz
                if(std::isnan(temp_freq_val) || temp_freq_val < 0 || temp_freq_val > 1200){
                    sprintf(errorMessage, 
                            "The frequency value (freq bin %d) is a nan or negative or very large (%e). Stop!", 
                            theFreqBin, temp_freq_val);
                    cout << "The gain filename is: " << filename << endl; 
                    throw std::runtime_error(errorMessage);
                }

                frequencies[theFreqBin] = temp_freq_val;

                /*
                then loop over the channels, splitting most on the comma ","
                Because the "separating" character for the very last channel is a newline (\n),
                we have to loop over n_channels - 1 here,
                and then change to the newline character for the final channel
                (see below).
                */
                int numColsPair = 0;
                while(numColsPair < gain_ch-1){	//numColsPair is the number of column pairs e.g. columns
                                                //2 and 3 correspond to gain and phase of channel 0.
                  
                  //get and store the gain values
                  getline(gainFile, line, ',');
                  double temp_gain_val = atof(line.c_str());

                  if(std::isnan(temp_gain_val) || temp_gain_val < 0 || temp_gain_val > 1E6){
                      sprintf(errorMessage, 
                                            "A gain value (freq bin %d, ch %d) is a nan or negative or very large (%e). Stop!", 
                                            theFreqBin, numColsPair, temp_gain_val);
                      cout << "The gain filename is: " << filename << endl; 
                      throw std::runtime_error(errorMessage);
                  }

                  gains[numColsPair][theFreqBin] = temp_gain_val;

                  //get and store the phase values
                  getline(gainFile, line, ',');
                  double temp_phase_val = atof(line.c_str()); 

                  if(std::isnan(temp_phase_val)){
                      sprintf(errorMessage, 
                                            "A phase value (freq bin %d, ch %d) is a nan. Stop!", 
                                            theFreqBin, numColsPair);
                    cout << "The gain filename is: " << filename << endl; 
                    throw std::runtime_error(errorMessage);
                  }

                  phases[numColsPair][theFreqBin] = temp_phase_val;

                  numColsPair++; // advance number of column pair

                }
                         

                // once more to get the final channel, this time we need to detect the newline character after getting the last gain
                // NB: at this point, numColsPair == final channel number, so we can just use it
                // (no need to increment numColsPair again)
                
                getline(gainFile, line, ','); //getting last gain
                double temp_gain_val = atof(line.c_str());

                gains[numColsPair][theFreqBin] = temp_gain_val;
              
                getline(gainFile, line, '\n'); //getting last phase
                double temp_phase_val = atof(line.c_str());

                phases[numColsPair][theFreqBin] = temp_phase_val;

                // now we're done!
                theLineNo++; //advance the line number


            }
        }
    }
    gainFile.close();
    
    //This is the end of PART 1. Done getting data from the gain-phase file


    //This is the beginning of PART 2: Interpolate gain and phase values to the frequency binning used by AraSim (given "Freq" array)

    // the content of the vectors needs to be stuffed into arrays for the interpolator
    // so, copy over the vector of frequencies into an array
    
    double frequencies_asarray[numFreqBins];
    std::copy(frequencies.begin(), frequencies.end(), frequencies_asarray);

    ElectGain.resize(gain_ch); //resize ElectGain to have the size of number of channels
    ElectPhase.resize(gain_ch); //resize ElectPhase to have the size of number of channels

    // loop over channel, and do the interpolation
    for(int iCh=0; iCh<gain_ch; iCh++){
       
        // same issue as with the frequencies; we need to copy the results for this station and channel to an array
        double gains_asarray[numFreqBins];
        std::copy(gains[iCh].begin(), gains[iCh].end(), gains_asarray);
        double phases_asarray[numFreqBins];
        std::copy(phases[iCh].begin(), phases[iCh].end(), phases_asarray);
    
        // output value
        double interp_gains[freq_step];   // array for interpolated gain values
        double interp_phases[freq_step];   // array for interpolated phases values
    

        // now, do interpolation
        Tools::SimpleLinearInterpolation(
            numFreqBins, frequencies_asarray, gains_asarray, //From original binning
            freq_step, Freq.data(), interp_gains	//To the new binning
        );
           
        Tools::SimpleLinearInterpolation(
            numFreqBins, frequencies_asarray, phases_asarray, //From original binning
            freq_step, Freq.data(), interp_phases //To the new binning
        );
             
    
        // copy the interpolated values out
        for(int iFreqBin=0; iFreqBin<freq_step; iFreqBin++){
            ElectGain[iCh].push_back( interp_gains[iFreqBin] );
            ElectPhase[iCh].push_back( interp_phases[iFreqBin] );
        }
    }
      
    //This is the end of PART 2. Done interpolating gain and phase values to the binning of "Freq" array. 

    return;
}

// calculate the signal chain gain based on a data-driven noise model
inline void Detector::CalculateElectChain(Settings *settings) {
  
    const int detector = settings->DETECTOR;
    const int station = settings->DETECTOR_STATION;
      
    // set up the output frequency spacing for this event's specific DATA_BIN_SIZE -- matches frequency binning of Hmeas below
    const double dt = settings->TIMESTEP; // seconds 
    const double df_fft = 1./ ( (double)(settings->DATA_BIN_SIZE) * dt ); // the frequency step
    const int nFreqs = settings->DATA_BIN_SIZE/2.;
    double interp_frequencies_databin[nFreqs];   // array for interpolated FFT frequencies
   
    // set the frequencies
    for(int i=0; i < nFreqs; i++) {
        interp_frequencies_databin[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
    }    

    // get thermal noise level from data for this station & livetime config 
    std::vector< std::vector<double> > Hmeas = GetRayleighFitVector_databin(station, settings);

    // calculate theoretical expectation for thermal noise

    const double splitterFactor = GetSplitterFactor(settings);
    
    std::vector< std::vector<double> > Htot(16, std::vector<double>(nFreqs, 0));
    const double Z0 = 50; // ohms - characteristic impedance
    const double Tamp = 220; // K - amplifier temp
    const double Tice = 247; // K - ice temp
    
    // get correct bandwidth for ARA vs PA DAQs
    const double bandWidth = (detector < 5)?  850e6-150e6 : 720e6-130e6; // Hz

    for(int rfChan = 0; rfChan < 16; ++rfChan) {
    
        const int sj = getStringfromArbAntID(0, rfChan); // hard code to station 0
        const int ak = getAntennafromArbAntID(0, rfChan);
        const double n_eff = icemodel->GetEffectiveN(stations[0].strings[sj].antennas[ak]);
      
        std::vector<double> Ttot(nFreqs, 0);
        
        // get appropriate trasmittances (antenna-type specific)
        {
            // choose correct antenna type for this channel
            EAntennaType type;
            if(detector == 4) { // A1-5 case

                if(rfChan < 4) {
                    type = eVPolTop;
                }      
                else if(rfChan < 8) {
                    type = eVPol;
                }
                else {
                    type = eHPol;
                }
            
            }
            else if(detector == 5) { // PA case
                
                if(rfChan < 8) { // even channel 5 is a bottom Vpol
                    type = eVPol;
                }
                else if(rfChan < 10) {
                    type = eHPol;
                }
                else if(rfChan%2 == 0) {
                    type = eVPol;
                }
                else {
                    type = eVPolTop;
                }
            }
            else {
                throw runtime_error("Detector type unsupported for automated data-driven gain model calculation!");
            }

            // calculate ice contribution to Ttot at each frequency for this channel 
            // uses loaded antenna model for transmittance
            for(int i = 0; i < nFreqs; ++i) {
                const double freq = interp_frequencies_databin[i];
                const double transm = GetTransm_OutZero(rfChan, freq, n_eff);
                Ttot[i] = pow(transm, 2)*Tice;
            } 
        }
      
        // get appropriate noise figure of LNA (station-specific)  
        {
            // calculate amplifier contribution to Ttot at each frequency for this channel 
            for(int i = 0; i < nFreqs; ++i) { 
                const double thisNF = amplifierNoiseFig_ch[rfChan][i];
                Ttot[i] += (thisNF-1)*Tamp;
            }
        }

        // calculate Htot
        {
            for(int i = 0; i < nFreqs; ++i) { 
                // theoretical expectation
                Htot[rfChan][i] = sqrt(KBOLTZ * Ttot[i] * Z0 * bandWidth * dt);

                // account for fraction of power going to digitizer path
                Htot[rfChan][i] *= splitterFactor;
            }
        }
    }
    
    // finally calculate the gain and replace previous gain values (retain phase values)
    ElectGain.clear(); // clear previous values 
    ElectGain.resize(16, vector<double>(freq_step, 0));

    // save the pre-bandpass amplitude  
    for(int rfChan = 0; rfChan < 16; ++rfChan) {

        vector<double> buffGain(nFreqs, 0);
        for(int i = 0; i < nFreqs; ++i) { 
            buffGain[i] = Hmeas[rfChan][i]/Htot[rfChan][i];
            if(settings->REPLICATE_2024_ELECT_BANDPASS > 0) { // pre-3afacb4: 150-850 MHz tanh window on the amplitude
                const double thisFreq = interp_frequencies_databin[i];
                const double lo = (detector < 5)? 150 : 130, hi = (detector < 5)? 850 : 720, width = 10;
                buffGain[i] *= (tanh((thisFreq - lo)/width) + 1)/2.;
                buffGain[i] *= (tanh((hi - thisFreq)/width) + 1)/2.;
            }
        }
     
        // interpolate back onto the original frequency binning for the gain
        Tools::SimpleLinearInterpolation(nFreqs, interp_frequencies_databin, (double*)&buffGain[0],
                                         freq_step, Freq.data(), (double*)&ElectGain[rfChan][0]);
    }
            
    // parameters for bandpass [MHz]
    const int loFreq = (detector < 5)? 150 : 130;
    const int hiFreq = (detector < 5)? 850 : 720;
    const int order = 4;
  
    // apply Butterworth bandpass to make sure we don't get any surprises out of band 
    // (not with REPLICATE_2024_ELECT_BANDPASS, which applied the tanh window above instead)
    for(int i = 0; i < freq_step && settings->REPLICATE_2024_ELECT_BANDPASS <= 0; ++i) {
        const double thisFreq = Freq[i];

        // get filter response
        complex<double> bp = Tools::butterworth_bp_filter_response(thisFreq, loFreq, hiFreq, order);   

        for(int rfChan = 0; rfChan < 16; ++rfChan) {
        
            // get system gain components
            double syst_mag = ElectGain[rfChan][i];
            double syst_phase = ElectPhase[rfChan][i];
    
            // form complex system gain
            complex<double> H_system = polar(syst_mag, syst_phase);
            
            // apply filter to system gain
            complex<double> H_system_bp = bp * H_system;

            // replace previous gain values with resulting magnitude and phase
            ElectGain[rfChan][i] = abs(H_system_bp);
            ElectPhase[rfChan][i] = arg(H_system_bp);
        } 
    }

    return;
}


inline void Detector::ReadTrig_Delays_Masking(string filename, Settings *settings1) { //will return trigger delays and channels masked from trigger logic

    //First, let's check that the file exists and the format is correct
    
    // check if the file with delays + masking exists
    char errorMessage[400];
    struct stat buffer;

    bool trigFileExists = (stat(filename.c_str(), &buffer)==0);
    if (!trigFileExists){
        sprintf(errorMessage, "Trigger formation file is not found (trigger file exists %d) ", trigFileExists);
        cout << "The not found trigger formation filename is: " << filename << endl;
        cerr << errorMessage << endl;
        cerr << "Defaulting to custom trigger formation file" << endl;
        filename = string(getenv("ARA_SIM_DIR"))+"/data/trigger/delays_masking_custom.csv";
        cout << "Defaulted to custom trigger formation from file: " << filename << endl;
    }

    ifstream trigFile(filename.c_str()); // open the file
    string line; // a dummy variable we can stream over

    // if the trigger formation file exists, then make sure our user has formatted the file correctly
    // in particular, it means we really need to see the word "Channel No." as the first word in the header file 

    string expected_first_column_header = "Channel";
    if(trigFile.is_open()){
        getline(trigFile, line, ',');
        string first_header_entry = line.c_str();
        if (! (first_header_entry == expected_first_column_header)){
            sprintf(errorMessage,
                      "The first word of the header line is '%s'. It was expected to be '%s'. Please double check file format!!",
                      first_header_entry.c_str(),
                      expected_first_column_header.c_str());
            cout << "The trigger formation filename is: " << filename << endl;
            throw std::runtime_error(errorMessage);
        }
    }

    else{
        sprintf(errorMessage, "Trigger formation file did not open correctly.");
        cout << "The trigger formation filename is: " << filename << endl;
        throw std::runtime_error(errorMessage);
    }

    // go back to the beginning of the file
    // we have already verified that the file exists, so no need to check again...
    trigFile.clear();
    trigFile.seekg(0, ios::beg);


    // Figure out how many columns we have, to check we get the four expected columns 
    int numCommas = 0;
    int theLineNo = 0;
    if(trigFile.is_open()){
      if(theLineNo==0){
          getline(trigFile, line, '\n');
          std::string first_line = line.c_str();
          numCommas = int(std::count(first_line.begin(), first_line.end(), ','));
          theLineNo++;
      }
    }

    if(!(numCommas==3)){
        sprintf(errorMessage, "Trigger formation file does not have expected columns: Channel, cable-delay, masked-ant, delay-enable\n");
        cout << "The trigger formation filename is: " << filename << endl;
        throw std::runtime_error(errorMessage);
    }

    trigFile.clear(); // back to the beginning of the file again
    trigFile.seekg(0, ios::beg);

    
    //Second, let us extract the data from the file

    // Figure out how many channels there are
    int lineCount = 0;
    if(trigFile.is_open()){
        while(trigFile.peek()!=EOF){
            getline(trigFile, line);
            lineCount++;
        }
    }

    trigFile.clear(); // back to the beginning of the file again
    trigFile.seekg(0, ios::beg);
    int numChannels = lineCount - 1; // one row is dedicated to headers; number of channels is therefore # rows - 1			
    
    //Set up containers to stream the csv file into.
    
    //vector of delays
    triggerDelay.resize(numChannels); // resize to account for the number of channels
    
    //vector of trigger masking
    triggerMask.resize(numChannels); // resize to account for the number of channels
    
    //vector for active delays
    activeDelay.resize(numChannels); // resize to account for the number of channels

    theLineNo = 0; // reset this counter
    if (trigFile.is_open()){
        while(trigFile.peek()!=EOF){

            if(theLineNo == 0 ){
                // skip the first line (the header file)
                getline(trigFile, line);
                theLineNo++;
            }
            else{
                /* 
                from the second line forward, read in the values
                the first column is the channel number
                the second has the trigger delay values,
                the third determines if the channel is in trigger (masking),
                the fourth determines if the channel has active delays	
                */

                // first, peel off the channel no.
                int chBin = theLineNo -1 ;
                getline(trigFile, line, ',');
                double temp_channel_val = atof(line.c_str());
                if(std::isnan(temp_channel_val) || temp_channel_val < 0){
                    sprintf(errorMessage,
                              "The channel no. %d is a nan or negative (%e). Stop!",
                              chBin, temp_channel_val);
                    cout << "The trigger formation filename is: " << filename << endl;
                    throw std::runtime_error(errorMessage);
                }
  
                /*
                then loop over the columns, splitting most on the comma ","
                Because the "separating" character for the very last column is a newline (\n),
                we need to change to the newline character for the final column
                (see below).
                */
                  
                //get and store the trigger delay values
                getline(trigFile, line, ',');
                double temp_delay_val = atof(line.c_str());		
  
                if(std::isnan(temp_delay_val) || temp_delay_val < 0 || temp_delay_val > 1E6){
                     sprintf(errorMessage,
                             "A delay value (ch %d) is a nan or negative or very large (%e). Stop!",
                              chBin, temp_delay_val);
                     cout << "The trigger formation filename is: " << filename << endl;
                     throw std::runtime_error(errorMessage);
                }

                triggerDelay[chBin] = temp_delay_val;

                //get and store the value for trigger masking decision
                getline(trigFile, line, ',');
                int temp_mask_val = atof(line.c_str());

                if(!(temp_mask_val==1 || temp_mask_val==0)){
                    sprintf(errorMessage,
                              "Trigger masking decision value (ch %d) is different than 0 or 1. Stop!",
                              chBin);
                    cout << "The trigger formation filename is: " << filename << endl;
                    throw std::runtime_error(errorMessage);
                }

                triggerMask[chBin] = temp_mask_val;	


                // once more to get the final column, this time we need to detect the newline character		

                //get and store the value to activate delay
                getline(trigFile, line, '\n');
                int temp_activeDelay_val = atof(line.c_str());

                if(!(temp_activeDelay_val==1 || temp_activeDelay_val==0)){
                    sprintf(errorMessage,
                              "Decision value to activate delay (ch %d) is different than 0 or 1. Stop!",
                              chBin);
                    cout << "The trigger formation filename is: " << filename << endl;
                    throw std::runtime_error(errorMessage);
                }

                activeDelay[chBin] = temp_activeDelay_val;

                // now we're done!
                theLineNo++; //advance the line number
            }		
        }
    }
    trigFile.close();

    return;
}


inline void Detector::ReadGainOffset_TestBed(string filename, Settings *settings1) {    // will return gain offset (unit in voltage) for different chs

    if (settings1->USE_MANUAL_GAINOFFSET == 1) {

        if (settings1->USE_CH_GAINOFFSET == 1) {

            ifstream GainOffset( filename.c_str() );
            
            string line;
            int N=0;
            
            if ( GainOffset.is_open() ) {
                while (GainOffset.good() ) {
                    getline (GainOffset, line);
                    
                    GainOffset_TB_ch.push_back( atof( line.c_str() ) );
                    cout<<"GainOffset ch"<<N<<" : "<<GainOffset_TB_ch[N]<<endl;
                    
                    N++;
                }
                GainOffset.close();
            }
        }

        else {// not using gain offset file, but just use same gainoffset value to all channels
            for (int N=0; N<16; N++) {
                GainOffset_TB_ch.push_back( settings1->MANUAL_GAINOFFSET_VALUE );
            }
        }

    }
    // use manual gain offset from setup file
    else if (settings1->USE_MANUAL_GAINOFFSET == 0) {
        for (int i=0; i<params.number_of_antennas; i++) { 
            GainOffset_TB_ch.push_back( 1. );
        }
    }

    return;
}

inline void Detector::ReadThres_TestBed( string filename, Settings *settings1){
    if (settings1->TRIG_THRES_MODE != 1){
        for (int N=0; N<16; N++) {
            Thres_TB_ch.push_back(settings1->POWERTHRESHOLD);
            cout<<"Thres ch"<<N<<" : "<<Thres_TB_ch[N]<<endl;
        }
    }
    else if (settings1->TRIG_THRES_MODE == 1){
        ifstream Thres( filename.c_str() );
            
        string line;
            
        int N=0;
            
        if ( Thres.is_open() ) {
            while (Thres.good() ) {
                getline (Thres, line);
                      
                Thres_TB_ch.push_back( atof( line.c_str() ) );
                cout<<"Thres ch" << N << " : " << Thres_TB_ch[N] << endl;
                      
                N++;
            }
            Thres.close();
        }
    }

    return;
}


inline void Detector::ReadThresOffset_TestBed(string filename, Settings *settings1) {    // will return gain offset (unit in voltage) for different chs

    // no threshold offset (just use 1)
    if ( settings1->TRIG_THRES_MODE == 0 ) {
        for (int N=0; N<16; N++) {
            ThresOffset_TB_ch.push_back(1.);
            cout<<"ThresOffset ch"<<N<<" : "<<ThresOffset_TB_ch[N]<<endl;
        }
    }
    else if ( settings1->TRIG_THRES_MODE == 1 ) {
        for (int N=0; N<16; N++) {
            ThresOffset_TB_ch.push_back(1.);
            cout<<"ThresOffset ch"<<N<<" : "<<ThresOffset_TB_ch[N]<<endl;
        }
    }
    else if ( settings1->TRIG_THRES_MODE == 2 ) {
        for (int N=0; N<16; N++) {
            ThresOffset_TB_ch.push_back( pow(GainOffset_TB_ch[N],2) );
            cout<<"ThresOffset ch"<<N<<" : "<<ThresOffset_TB_ch[N]<<endl;
        }
    }

    return;
}


inline void Detector::ReadTemp_TestBed(string filename, Settings *settings1) {    // will return gain offset (unit in voltage) for different chs

    ifstream Temp( filename.c_str() );
    
    string line;
    
    int N=0;
    
    if ( Temp.is_open() ) {
        while (Temp.good() ) {
            getline (Temp, line);
            
            Temp_TB_ch.push_back( atof( line.c_str() ) );
            cout<<"System temp ch"<<N<<" : "<<Temp_TB_ch[N]<<endl;
            
            N++;
        }
        Temp.close();
    }

    return;
}

inline void Detector::ReadRFCM_TestBed(string filename, Settings *settings1) {    // will return gain (dB) with same freq bin with antenna gain
    
    ifstream RFCM( filename.c_str() );
    
    string line;
    
    vector <double> xfreq_tmp;
    vector <double> ygain_tmp;
    
    if ( RFCM.is_open() ) {
        while ( getline (RFCM, line)) {
           
            if(line.empty()) {
                continue;
            } 

            xfreq_tmp.push_back( atof( line.substr(0, line.find_first_of(",")).c_str() )*1.e-6 ); // from Hz to MHz
            ygain_tmp.push_back( atof( line.substr(line.find_first_of(",") + 1).c_str() ) );
            
        }
        RFCM.close();
    }
    
    else {
        cout<<"RFCM file can not opened!!"<<endl;
    }    

    const int N = (int)xfreq_tmp.size();
    if (N < 2 || (int)ygain_tmp.size() != N) {
        throw runtime_error("RFCM gain file has insufficient/mismatched rows: " + filename);
    }

    vector<double> xfreq = xfreq_tmp;
    vector<double> ygain = ygain_tmp;  // need array for Tools::SimpleLinearInterpolation
    vector<double> xfreq_databin(settings1->DATA_BIN_SIZE/2);   // array for FFT freq bin
    vector<double> ygain_databin(settings1->DATA_BIN_SIZE/2);   // array for gain in FFT bin
    double df_fft;
    
    df_fft = 1./ ( (double)(settings1->DATA_BIN_SIZE) * settings1->TIMESTEP );
    
    for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) {     // this one is for DATA_BIN_SIZE
        xfreq_databin[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
    }

    // check if there's pre assigned chs
    int ch_no = RFCM_TB_databin_ch.size();
    RFCM_TB_ch.assign(ch_no, std::vector<double>(freq_step));   
    
    // Tools::SimpleLinearInterpolation will return RFCM array (in dB)
    Tools::SimpleLinearInterpolation( N, xfreq.data(), ygain.data(), freq_step, Freq.data(), RFCM_TB_ch[ch_no].data() );
    
    Tools::SimpleLinearInterpolation( N, xfreq.data(), ygain.data(), settings1->DATA_BIN_SIZE/2, xfreq_databin.data(), ygain_databin.data() );

    // store frequency bins (should be okay if this is overwritten since it's defined in this function, so should be the same)
    RFCM_TB_freq = xfreq_databin;

    // set vector array size to number of chs
    RFCM_TB_databin_ch.resize(ch_no+1);
    
    for (int i=0;i<settings1->DATA_BIN_SIZE/2;i++) { 
        RFCM_TB_databin_ch[ch_no].push_back( ygain_databin[i] );
    }
   
    return; 
}

double Detector::GetRFCMGain_OutZero(int ch, double freq) {

  const int nFreq = (int)RFCM_TB_freq.size();
  const double dfreq = RFCM_TB_freq[1] - RFCM_TB_freq[0]; 
  const int bin = (int)( (freq - RFCM_TB_freq[0]) / dfreq )+1;

  vector<double>* RFCM_TB = &RFCM_TB_databin_ch[ch];

  if(freq == RFCM_TB_freq[0])
    return RFCM_TB->front();
  
  if(freq == NoiseFig_freq.back())
    return RFCM_TB->back();
 
  if(bin <= 0 || bin >= nFreq)
    return 0;

  const double m = (RFCM_TB->at(bin) - RFCM_TB->at(bin-1))/(RFCM_TB_freq[bin] - RFCM_TB_freq[bin-1]);
  const double b = RFCM_TB->at(bin-1); 
  
  return m*(freq - RFCM_TB_freq[bin-1]) + b; 

}

void Detector::ReadRFCM_New(Settings *settings1) {    // will return gain (dB) with same freq bin with antenna gain

    // We can use FilterGain array as a original array

    double xfreq_databin[settings1->DATA_BIN_SIZE/2];   // array for FFT freq bin
    double ygain_databin[settings1->DATA_BIN_SIZE/2];   // array for gain in FFT bin
    double df_fft;
    
    df_fft = 1./ ( (double)(settings1->DATA_BIN_SIZE) * settings1->TIMESTEP );

    for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) {     // this one is for DATA_BIN_SIZE
        xfreq_databin[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
    }

    int RFCM_ch = RFCM_TB_databin_ch.size();

    for (int ch=0; ch<RFCM_ch; ch++) {
        Tools::SimpleLinearInterpolation( freq_step, Freq.data(), RFCM_TB_ch[ch].data(), settings1->DATA_BIN_SIZE/2, xfreq_databin, ygain_databin );
            
        RFCM_TB_databin_ch[ch].clear();
        
        for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) { 
            RFCM_TB_databin_ch[ch].push_back( ygain_databin[i] );
        }
    }

    return;
}

inline void Detector::ReadRayleighFit_TestBed(string filename, Settings *settings1) {    // will read Rayleigh fit result from the file

    ifstream Rayleigh_file( filename.c_str() );
    
    string line;
    
    int init = 1;
    int ch_loop = 0;
    
    vector <double> xfreq_tmp;
    vector <vector <double> > fit_tmp; // 2d array for ch

    fit_tmp.resize(16); // start with max number of chs
    int ch_no=0; // this is actual number of chs from file (will be obtained)
    int total_line = 0;

    int ch_tmp;
    double fit_tmp_tmp;
    double freq_tmp_tmp;

    if ( Rayleigh_file.is_open() ) {
        while (Rayleigh_file.good() ) {
            
            if (init == 1) { // ok, skip first line
                getline (Rayleigh_file, line);
                init++;
            }
            else { // from second line, read
                getline (Rayleigh_file, line, ',');
                freq_tmp_tmp = atof( line.c_str() ); // freq in MHz

                getline (Rayleigh_file, line, ',');
                ch_tmp = atof( line.c_str() ); // channel number (skip)

                getline (Rayleigh_file, line, ',');
                fit_tmp_tmp = atof( line.c_str() ); // fit result
                
                fit_tmp[ch_tmp].push_back( fit_tmp_tmp ); // fit result

                if (ch_tmp == 0) { 
                    xfreq_tmp.push_back( freq_tmp_tmp );
                }

                getline (Rayleigh_file, line, '\n');
                
                total_line++;
            }

        }
        Rayleigh_file.close();
    }
    
    else {
        cout<<"Rayleigh file can not opened!!"<<endl;
    }

    int N = (int)xfreq_tmp.size() - 1;
    total_line = total_line - 1;
    ch_no = total_line / N;

    fit_tmp.resize(ch_no); // now resize (no data part will be removed)

    RayleighFit_ch = ch_no;

    
    vector<double> xfreq = xfreq_tmp;  // need array for Tools::SimpleLinearInterpolation
    vector<double> Rayleigh;

    vector<double> xfreq_databin(settings1->DATA_BIN_SIZE/2);   // array for FFT freq bin
    vector<double> Rayleigh_databin(settings1->DATA_BIN_SIZE/2);   // array for gain in FFT bin
    double df_fft;
    
    df_fft = 1./ ( (double)(settings1->DATA_BIN_SIZE) * settings1->TIMESTEP );
    
    // now below are values that shared in all channels
    for (int i=0;i<settings1->DATA_BIN_SIZE/2;i++) {     // this one is for DATA_BIN_SIZE
        xfreq_databin[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
    }   
 
    // set vector array size to number of chs
    Rayleigh_TB_databin_ch.resize(ch_no);
    
    // now loop over channels and do interpolation
    Rayleigh_TB_ch.assign(ch_no, std::vector<double>(freq_step)); // preallocate expected layout to fill below   
    for (int ch=0; ch<ch_no; ch++) {

        // copy fit values
        Rayleigh = fit_tmp[ch];

        // Tools::SimpleLinearInterpolation will return Rayleigh array (in dB)
        Tools::SimpleLinearInterpolation( N, xfreq.data(), Rayleigh.data(), freq_step, Freq.data(), Rayleigh_TB_ch[ch].data() );
        
        Tools::SimpleLinearInterpolation( N, xfreq.data(), Rayleigh.data(), settings1->DATA_BIN_SIZE/2, xfreq_databin.data(), Rayleigh_databin.data() );

        for (int i=0;i<settings1->DATA_BIN_SIZE/2;i++) { 
            Rayleigh_TB_databin_ch[ch].push_back( Rayleigh_databin[i] );
        }
    }
    
    return; 
    
}

//! A function to load the deep station rayleigh fits
/*!

    The function performs the loading of the deep station rayleigh fit results

    \param filename a string which is the path (absolute or relative) to the fits file
    \param settings a Settings class object
    \return void
*/
void Detector::ReadRayleighFit_DeepStation(string filename, Settings *settings){

    /*
    This function loads the result of the rayleigh noise fits.
    They are loaded into a map, with the key as the station number number,
    and the value as the fit results.
    The fit results are stored as a 2D vector, with one dimension representing
    the channel in the detector, the second dimension representing a frequency bin.
    (See below for more details.)
    */

    // first, check if the file exists
    char errorMessage[400];
    struct stat buffer;

    bool rayleighFileExists = (stat(filename.c_str(), &buffer)==0);
    if (!rayleighFileExists){
        sprintf(errorMessage, "Rayleigh noise fits file is not found (rayleigh file exists %d) ", rayleighFileExists);
        throw std::runtime_error(errorMessage);
    }

    ifstream rayleighFile(filename.c_str()); // open the file
    string line; // a dummy variable we can stream over

    // first, make sure our user has formatted the file correctly
    // in particular, it means we really need to see the word "Frequency" as the first word in the header file
    string expected_first_column_header = "Frequency";
    if(rayleighFile.is_open()){
        while(rayleighFile.good()){
            getline(rayleighFile, line, ',');
            string first_header_entry = line.c_str();
            if (! (first_header_entry == expected_first_column_header)){
                sprintf(errorMessage, 
                          "The first word of the header line is '%s'. It was expected to be '%s'. Please double check file format!!", 
                          first_header_entry.c_str(),
                          expected_first_column_header.c_str());
                throw std::runtime_error(errorMessage);
            }

            // otherwise, the first header of the file is correct, and we can proceed
            else {
                break;
            }
        }
    }
    else{
        sprintf(errorMessage, "Rayleigh noise file did not open correctly.");
        throw std::runtime_error(errorMessage);
    }

    // go back to the beginning of the file
    // we have already verified that the file exists, so no need to check again...
    rayleighFile.clear();
    rayleighFile.seekg(0, ios::beg);

    // second, figure out how many frequency bins are available
    int lineCount = 0;
    if(rayleighFile.is_open()){
        while(rayleighFile.peek()!=EOF){
            getline(rayleighFile, line);

            /*
            Double check to see if the line is a blank line.
            If it's a blank line, we should just skip it.
            The unsigned char conversion is meant to protected against
            undefined behavior when c is neither an unsigned char
            or not EOF.
            see: https://stackoverflow.com/questions/6444842/efficient-way-to-check-if-stdstring-has-only-spaces
            */

            // skip this line WITHOUT advancing the line counter
            if (std::all_of(line.begin(), line.end(), [](unsigned char c){ return std::isspace(c); })) {
                continue;
            }

            lineCount++;
        }
    }
    rayleighFile.clear(); // back to the beginning of the file again
    rayleighFile.seekg(0, ios::beg);
    int numFreqBins = lineCount - 1; // one row is dedicated to headers; number of freq bins is therefore # rows - 1

    // Set up containers to stream the csv file into.
    // vector of the frequencies
    std::vector<double> frequencies;
    frequencies.resize(numFreqBins); // resize to account for the number of frequency bins

    // Third, figure out how many columns we have.
    // This tells us how many channels we are reading in.
    // We expect 1 column for frequency, and N columns for channels.
    // So there should be (N channels + 1 Frequency) - 1 = N channels worth of commas.
    int numCommas = 0;
    int theLineNo = 0;
    if(rayleighFile.is_open()){
        while(rayleighFile.good()){
            if(theLineNo==0){
                getline(rayleighFile, line, '\n');
                std::string first_line = line.c_str();
                numCommas = int(std::count(first_line.begin(), first_line.end(), ','));
                theLineNo++;
            }
            else {
                break;
            }
        }
    }
    rayleighFile.clear(); // back to the beginning of the file again
    rayleighFile.seekg(0, ios::beg);
    RayleighFit_ch = numCommas; // also need to set this detector wide variable, 
                                // which specifies how many channels for which we have rayleigh data

    /*
    Fourth, we loop over the rows of the file again,
    and get the frequency values out, as well as the fit values.

    First, setup a vector of vectors to hold the fit values we stream in.
    The first dimension is for the number of channels (so this is "number of channels" long).
    The second dimension is for the number of frequency bins (so this is "number of frequency bins" long).
    (which goes first and which goes second is arbitrary; 
    the TestBed version does it in this order, so replicate here)
    */
    std::vector< std::vector <double> > fits; 
    fits.resize(RayleighFit_ch); // resize to account for number of channels
    for(int iCh=0; iCh<RayleighFit_ch; iCh++) { 
        fits[iCh].resize(numFreqBins); // resize to account for number of freq bins
    }

    theLineNo = 0; // reset this counter
    if (rayleighFile.is_open()){
        while(rayleighFile.good()){

            if(theLineNo == 0 ){
                // skip the first line (the header file)
                getline (rayleighFile, line);
                theLineNo++;
            }
            else{

                /*
                from the second line forward, read in the values
                the first column is the frequency
                the second, third, etc. column should be the fit values for all channels.
                so we need to loop over all the comma separated entries in the single line
                */

                // again check for blank lines
                // (see above for more details on how this was constructed)
                getline(rayleighFile, line, ',');

                // skip this line WITHOUT advancing the line counter
                if (std::all_of(line.begin(), line.end(), [](unsigned char c){ return std::isspace(c); })) {
                    continue;
                }

                // first, peel off the frequency
                int theFreqBin = theLineNo -1 ;
                double temp_freq_val = atof(line.c_str()); // the frequency in MHz
                if(std::isnan(temp_freq_val) || temp_freq_val < 0 || temp_freq_val > 1200){
                    sprintf(errorMessage, 
                              "A rayleigh frequency value (freq bin %d) is a nan or negative or very large (%e). Stop!", 
                              theFreqBin, temp_freq_val);
                    throw std::runtime_error(errorMessage);
                }
                frequencies[theFreqBin] = temp_freq_val;

                /*
                then loop over the channels, splitting most on the comma ","
                Because the "separating" character for the very last channel is a newline (\n),
                we have to loop over n_channels - 1 here,
                and then change to the newline characeter for the final channel
                (see below).
                */
                int numCols = 0;
                while(numCols < RayleighFit_ch-1){
                    getline(rayleighFile, line, ',');
                    double temp_fit_val = atof(line.c_str());
                    if(std::isnan(temp_fit_val) || temp_fit_val < 0 || temp_fit_val > 1E-5){
                        sprintf(errorMessage, 
                                  "A rayleigh fit value (freq bin %d, ch %d) is a nan or negative or very large (%e). Stop!", 
                                  theFreqBin, numCols, temp_fit_val);
                        throw std::runtime_error(errorMessage);
                    }
                    fits[numCols][theFreqBin] = temp_fit_val;
                    numCols++; // advance number of columns
                }

                // once more to get the final channel, this time we need to detect the newline character
                // NB: at this point, numCols == final channel number, so we can just use it
                // (no need to incremete numCols again)
                getline(rayleighFile, line, '\n');
                double temp_fit_val = atof(line.c_str());
                fits[numCols][theFreqBin] = temp_fit_val;

                // now we're done!
                theLineNo++; //advance the line number

            }
        }
    }
    rayleighFile.close();

    // stash the rayleigh sigma and the frequencies for this station
    rayleighFits_DeepStation_frequencies[settings->DETECTOR_STATION] = frequencies;
    rayleighFits_DeepStation_values[settings->DETECTOR_STATION] = fits;

    // done

    return;
}

//! A function to return the rayleigh fit vector with freq spacing set by DATA_BIN_SIZE
/*!

    The function searches over our map of stations -> rayleigh fit values,
    and identifies the right values.
    It has an important second job, which is to interpolate the fit values
    to the frequency base needed for THIS specific event.
    TODO: There's no great reason you couldn't cache these interpolated values.

    \param station the station we want returned
    \param setting a Settings object for the simulation in question
    \return the vector of interest
*/
std::vector< std::vector< double> > Detector::GetRayleighFitVector_databin(int station, Settings *settings){

    // try to find the vector of fits
    auto fits_iter = rayleighFits_DeepStation_values.find(station);
    if(fits_iter == rayleighFits_DeepStation_values.end()){
        char errorMessage[400];
        sprintf(errorMessage,
                  "Could not find the fits for station %d in the pre-loaded rayleigh fit vectors. \n Are you sure you called the ReadRayleigh_DeepStation function for this station?",
                  station
        );
    }
    auto this_station_original_fits = fits_iter->second;

    // ditto for frequencies
    auto freqs_iter = rayleighFits_DeepStation_frequencies.find(station);
    if(freqs_iter == rayleighFits_DeepStation_frequencies.end()){
        char errorMessage[400];
        sprintf(errorMessage,
                  "Could not find the frequencies for station %d in the pre-loaded rayleigh fit vectors. \n Are you sure you called the ReadRayleigh_DeepStation function for this station?",
                  station
        );
    }
    auto this_station_original_freqs = freqs_iter->second;

    // this stores the response vector interpolated for THIS SPECIFIC DATA_BIN_SIZE
    std::vector< std::vector< double > > rayleighFits_DeepStation_values_databin;
    rayleighFits_DeepStation_values_databin.resize(this_station_original_fits.size(), vector<double>(settings->DATA_BIN_SIZE/2)); // resize to match channel count
    
    // set up the output frequency spacing for this event's specific DATA_BIN_SIZE
    int n_bins = settings->DATA_BIN_SIZE / 2;
    double df_fft = 1./ ( (double)(settings->DATA_BIN_SIZE) * settings->TIMESTEP ); // the frequency step
    std::vector<double> interp_frequencies_databin(n_bins);   // array for interpolated FFT frequencies
    for(int i=0; i<settings->DATA_BIN_SIZE/2.; i++){
        // set the frequencies
        interp_frequencies_databin[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
    }

    // the content of the vectors needs to be stuffed into arrays for the interpolator
    // dumb, but oh well...
    // so, copy over the vector of frequencies into an array
    int numFreqBins = int(this_station_original_freqs.size());

    // loop over channel, and do the interpolation
    for(int iCh=0; iCh<this_station_original_fits.size(); iCh++){

        // output value
        std::vector<double> interp_fits_databin(n_bins);   // array for interpolated rayleigh fit values

        // now, do interpolation
        Tools::SimpleLinearInterpolation(
            numFreqBins, this_station_original_freqs.data(), this_station_original_fits[iCh].data(), // from the original binning
            settings->DATA_BIN_SIZE/2, interp_frequencies_databin.data(), interp_fits_databin.data() // to the new binning
        );

        // copy the interpolated values out
        for(int iFreqBin=0; iFreqBin<settings->DATA_BIN_SIZE/2; iFreqBin++) {
            rayleighFits_DeepStation_values_databin[iCh][iFreqBin] = interp_fits_databin[iFreqBin];
        }
    }

    return rayleighFits_DeepStation_values_databin;
}


void Detector::ReadNoiseFig_New(Settings *settings1) {    // will return gain (dB) with same freq bin with antenna gain

    // We can use FilterGain array as a original array
    cout<<"In ReadNoiseFig_New"<<endl;

    double xfreq_databin[settings1->DATA_BIN_SIZE/2];   // array for FFT freq bin
    double NoiseFig_databin[settings1->DATA_BIN_SIZE/2];   // array for gain in FFT bin
    double df_fft;
    
    df_fft = 1./ ( (double)(settings1->DATA_BIN_SIZE) * settings1->TIMESTEP );

    for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) {     // this one is for DATA_BIN_SIZE
        xfreq_databin[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
    }

    int NoiseFig_numCh = NoiseFig_databin_ch.size();
    cout<<"NoiseFig_numCh: "<<NoiseFig_numCh<<endl;

    for (int ch=0; ch<NoiseFig_numCh; ch++) {

        Tools::SimpleLinearInterpolation( freq_step, &Freq[0], NoiseFig_ch[ch].data(), settings1->DATA_BIN_SIZE/2, xfreq_databin, NoiseFig_databin );
            
        NoiseFig_databin_ch[ch].clear();
        
        for (int i=0;i<settings1->DATA_BIN_SIZE/2;i++) {
            if(i%100==0) { 
                cout<<"NoiseFig_databin: "<<NoiseFig_databin[i]<<endl;
            }
            NoiseFig_databin_ch[ch].push_back( NoiseFig_databin[i] );
        }
    }

    return;
}



/*
BAC, June 15 2022
It is not obvious to Brian why we need this function.
"All" it seems to do is interpolate Rayleigh_TB_ch onto 
the frequency spacing of Rayleigh_TB_databin_ch.
But it's not clear why that's not already handled in Detector::ReadRayleighFit_TestBed.
(It looks like it is.)
So I leave this function in place, but I'm not sure why we really need it.
*/
void Detector::ReadRayleigh_New(Settings *settings1) {    // will return gain (dB) with same freq bin with antenna gain

    // We can use FilterGain array as a original array

    double xfreq_databin[settings1->DATA_BIN_SIZE/2];   // array for FFT freq bin
    double Rayleigh_databin[settings1->DATA_BIN_SIZE/2];   // array for gain in FFT bin
    double df_fft;
    
    df_fft = 1./ ( (double)(settings1->DATA_BIN_SIZE) * settings1->TIMESTEP );

    for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) {     // this one is for DATA_BIN_SIZE
        xfreq_databin[i] = (double)i * df_fft / (1.E6); // from Hz to MHz
    }

    int Rayleigh_ch = Rayleigh_TB_databin_ch.size();

    for (int ch=0; ch<Rayleigh_ch; ch++) {
        Tools::SimpleLinearInterpolation( freq_step, Freq.data(), Rayleigh_TB_ch[ch].data(), settings1->DATA_BIN_SIZE/2, xfreq_databin, Rayleigh_databin );
            
        Rayleigh_TB_databin_ch[ch].clear();
        
        for (int i=0; i<settings1->DATA_BIN_SIZE/2; i++) { 
            Rayleigh_TB_databin_ch[ch].push_back( Rayleigh_databin[i] );
        }
    }

    return;
}

int Detector::GetTrigOffset( int ch, Settings *settings1 ){

    double mostDelay;
    int offset;
      
    if(activeDelay[ch]==0){ //value of 0 means the DAQ didn't record cable delays in data and must be added in simulations 
        mostDelay = *max_element(triggerDelay.begin(), triggerDelay.end());
        offset = int((mostDelay -  triggerDelay[ch]) / (settings1->TIMESTEP * 1e9));
    }
    else {
        offset = 0;
    }   
 
    return offset;
}

int Detector::GetTrigMasking( int ch){ 

    return triggerMask[ch]; 
}


double Detector::GetGainOffset( int StationID, int ch, Settings *settings1 ) { // returns voltage factor for specific channel gain off set

    if ( (StationID == 0)&&(settings1->DETECTOR==3) ) {  // if TestBed, we have offset values
        return GainOffset_TB_ch[ch];
    }
    else if ( settings1->TRIG_ONLY_LOW_CH_ON==1 ) {  // if only triggered by bottom chs with TB info
        return GainOffset_TB_ch[ch];
    }
    
    return 1.;// other stations, just return 1.
}


double Detector::GetThresOffset( int StationID, int ch, Settings *settings1 ) { // returns voltage factor for specific channel gain off set

    if ( (StationID == 0)&&(settings1->DETECTOR==3) ) {  // if TestBed, we have offset values
        return ThresOffset_TB_ch[ch];
    }
    else if ( settings1->TRIG_ONLY_LOW_CH_ON==1 ) {  // if only triggered by bottom chs with TB info
        return ThresOffset_TB_ch[ch];
    }
    
    return 1.;// other stations, just return 1.
}

double Detector::GetThres( int StationID, int ch, Settings *settings1 ){
    
    if ( (StationID == 0) && (settings1->DETECTOR==3) ) { 
        return Thres_TB_ch[ch];
    }
    else if ( settings1->TRIG_ONLY_LOW_CH_ON==1 ) {  // if only triggered by bottom chs with TB info
        return Thres_TB_ch[ch];
    }

    return settings1->POWERTHRESHOLD;
}

double Detector::GetTemp( int StationID, int ch, Settings *settings1 ) {  // returns system temp for specific channel

    if ( (StationID == 0)&&(settings1->DETECTOR==3) ) {  // if TestBed, we have offset values
        return Temp_TB_ch[ch];
    }
    else if ( settings1->TRIG_ONLY_LOW_CH_ON==1 ) {  // if only triggered by bottom chs with TB info
        return Temp_TB_ch[ch];
    }
    
    return settings1->NOISE_TEMP;// other stations, just return setup NOISE_TEMP
}


void Detector::getDiodeModel(Settings *settings1) {
    
    //  this is our homegrown diode response function which is a downgoing gaussian followed by an upward step function
    TF1 *fdown1=new TF1("fl_down1","[3]+[0]*exp(-1.*(x-[1])*(x-[1])/(2*[2]*[2]))",-300.E-9,300.E-9);
    fdown1->SetParameter(0,-0.8);
    fdown1->SetParameter(1,15.E-9);
    fdown1->SetParameter(2,2.3E-9);
    fdown1->SetParameter(3,0.);
    
    TF1 *fdown2=new TF1("fl_down2","[3]+[0]*exp(-1.*(x-[1])*(x-[1])/(2*[2]*[2]))",-300.E-9,300.E-9);
    fdown2->SetParameter(0,-0.2);
    fdown2->SetParameter(1,15.E-9);
    fdown2->SetParameter(2,4.0E-9);
    fdown2->SetParameter(3,0.);
    
    maxt_diode= settings1->MAXT_DIODE;
    maxt_diode_bin = (int)( maxt_diode / TIMESTEP );
    idelaybeforepeak= settings1->IDELAYBEFOREPEAK_DIODE;
    iwindow= settings1->IWINDOW_DIODE;
    ibinshift = NFOUR/4 - (int)( maxt_diode / TIMESTEP );
    
    TF1 *f_up=new TF1("f_up","[0]*([3]*(x-[1]))^2*exp(-(x-[1])/[2])",-200.E-9,100.E-9);
    
    f_up->SetParameter(2,7.0E-9);
    f_up->SetParameter(0,1.);
    f_up->SetParameter(1,18.E-9);
    f_up->SetParameter(3,1.E9);
    
    double sum=0.;
	
    f_up->SetParameter(0,-1.*sqrt(2.*PI)*(fdown1->GetParameter(0)*fdown1->GetParameter(2)+fdown2->GetParameter(0)*fdown2->GetParameter(2))/(2.*pow(f_up->GetParameter(2),3.)*1.E18));
	
    for (int i=0;i<NFOUR/2;i++) {
        
        diode_real.push_back(0.);   // first pushback 0. value  (this is actually not standard way though works fine)
	    
        if (i<(int)(maxt_diode/TIMESTEP)) { // think this is same with above commented if
            
            diode_real[i]=fdown1->Eval((double)i*TIMESTEP)+fdown2->Eval((double)i*TIMESTEP);
            if (i>(int)(f_up->GetParameter(1)/TIMESTEP)) {
                diode_real[i]+=f_up->Eval((double)i*TIMESTEP);
            }
            
            sum+=diode_real[i];
        }
    }
    
    // now get f domain response with realft
    double diode_real_fft[settings1->DATA_BIN_SIZE*2];  // double sized array for myconvlv
    double diode_real_fft_half[NFOUR];    // double sized array for NFOUR/2
    double diode_real_fft_double[NFOUR*2];    // test with NFOUR*2 array
    
    
    for (int i=0; i<settings1->DATA_BIN_SIZE*2; i++) {  // 512 bin added for zero padding
        if ( i<(int)(maxt_diode/TIMESTEP) ) { 
            diode_real_fft[i] = diode_real[i];
        }
        else { 
            diode_real_fft[i] = 0.;
        }
    }
    
    for (int i=0; i<NFOUR; i++) {
        if ( i<(int)(maxt_diode/TIMESTEP) ) { 
            diode_real_fft_half[i] = diode_real[i];
        }
        else {
            diode_real_fft_half[i] = 0.;
        }
    }
    
    // test for double size array
    for (int i=0; i<NFOUR*2; i++) {
        if ( i<(int)(maxt_diode/TIMESTEP) ) { 
            diode_real_fft_double[i] = diode_real[i];
        }
        else { 
            diode_real_fft_double[i] = 0.;
        }
    }
    
    // forward FFT
    Tools::realft(diode_real_fft,1,settings1->DATA_BIN_SIZE*2);
    
    // forward FFT for half size array
    Tools::realft(diode_real_fft_half,1,NFOUR);
    
    // forward FFT for double size array
    Tools::realft(diode_real_fft_double,1,NFOUR*2);
    
    fdiode_real_databin.clear();
    fdiode_real.clear();
    fdiode_real_double.clear();
    
    // save f domain diode response in fdiode_real
    for (int i=0; i<settings1->DATA_BIN_SIZE*2; i++) { 
        fdiode_real_databin.push_back( diode_real_fft[i] );
    }
    
    // save f domain diode response in fdiode_real_half
    for (int i=0; i<NFOUR; i++) { 
        fdiode_real.push_back( diode_real_fft_half[i] ); 
    }
    
    // save f domain diode response in fdiode_real_double
    for (int i=0; i<NFOUR*2; i++ ) { 
        fdiode_real_double.push_back( diode_real_fft_double[i] );
    }
   
    delete fdown1;
    delete fdown2;
    delete f_up;
 
    return; 
}

vector<double> Detector::getDiodeModel(const int len, Settings *settings1) {
    // creates diode model vector of length len
    //  this is our homegrown diode response function which is a downgoing gaussian followed by an upward step function
    TF1 *fdown1=new TF1("fl_down1","[3]+[0]*exp(-1.*(x-[1])*(x-[1])/(2*[2]*[2]))",-300.E-9,300.E-9);
    fdown1->SetParameter(0,-0.8);
    fdown1->SetParameter(1,15.E-9);
    fdown1->SetParameter(2,2.3E-9);
    fdown1->SetParameter(3,0.);

    TF1 *fdown2=new TF1("fl_down2","[3]+[0]*exp(-1.*(x-[1])*(x-[1])/(2*[2]*[2]))",-300.E-9,300.E-9);
    fdown2->SetParameter(0,-0.2);
    fdown2->SetParameter(1,15.E-9);
    fdown2->SetParameter(2,4.0E-9);
    fdown2->SetParameter(3,0.);

    maxt_diode= settings1->MAXT_DIODE;
    
    TF1 *f_up=new TF1("f_up","[0]*([3]*(x-[1]))^2*exp(-(x-[1])/[2])",-200.E-9,100.E-9);

    f_up->SetParameter(2,7.0E-9);
    f_up->SetParameter(0,1.);
    f_up->SetParameter(1,18.E-9);
    f_up->SetParameter(3,1.E9);
    

    double sum=0.;
	
    f_up->SetParameter(0,-1.*sqrt(2.*PI)*(fdown1->GetParameter(0)*fdown1->GetParameter(2)+fdown2->GetParameter(0)*fdown2->GetParameter(2))/(2.*pow(f_up->GetParameter(2),3.)*1.E18));

    diode_real.clear();

    for (int i=0;i<NFOUR/2;i++) {
        
        diode_real.push_back(0.);   // first puchback 0. value  (this is actually not standard way though works fine)
	    
        if (i<(int)(maxt_diode/TIMESTEP)) { // think this is same with above commented if
            diode_real[i]=fdown1->Eval((double)i*TIMESTEP)+fdown2->Eval((double)i*TIMESTEP);
            if (i>(int)(f_up->GetParameter(1)/TIMESTEP)) {
                diode_real[i]+=f_up->Eval((double)i*TIMESTEP);
            }
            
            sum+=diode_real[i];
        }
    }

    std::vector<double> diode_real_fft(len, 0.0);  

    for (int i=0; i < len; i++) {  
        if ( i<(int)(maxt_diode/TIMESTEP) ) { 
            diode_real_fft[i] = diode_real[i];
        }
        else { 
            diode_real_fft[i] = 0.;
        }
    }

    // forward FFT
    Tools::realft(diode_real_fft.data(),1,len);

    vector<double> fdiode; 

    // save f domain diode response in fdiode
    for (int i=0; i < len; i++) { 
        fdiode.push_back( diode_real_fft[i] );
    }

    delete fdown1;
    delete fdown2;
    delete f_up;
    
    return fdiode;
}


// this is a test version for getting new noise waveforms for each event
// for a best performance, we can just set a new reasonable DATA_BIN_SIZE and make new values for those
void Detector::get_NewDiodeModel(Settings *settings1) {

    std::vector<double> diode_real_fft(settings1->DATA_BIN_SIZE * 2);  // double sized vector for myconvlv

    for (int i=0; i<settings1->DATA_BIN_SIZE*2; i++) {  // 512 bin added for zero padding
        if ( i<(int)(maxt_diode/TIMESTEP) ) { 
            diode_real_fft[i] = diode_real[i];
        }
        else { 
            diode_real_fft[i] = 0.;
        }
    }

    // forward FFT
    Tools::realft(diode_real_fft.data(),1,settings1->DATA_BIN_SIZE*2);

    // clear previous data as we need new diode response array for new DATA_BIN_SIZE
    fdiode_real_databin.clear();

    // save f domain diode response in fdiode_real
    for (int i=0; i<settings1->DATA_BIN_SIZE*2; i++) { 
        fdiode_real_databin.push_back( diode_real_fft[i] );
    }

    return;
}



void Detector::PrepareVectorsInstalled(){
    
    ARA_station temp_station;
    Antenna_string temp;
    Antenna_string temp_string;
    Antenna temp_antenna;
    Surface_antenna temp_surface;
    
    // prepare vectors
    for (int i=0; i<params.number_of_stations; i++) {
        stations.push_back(temp_station);
        
        for (int j = 0; j < InstalledStations[i].nSurfaces; j++) { 
            stations[i].surfaces.push_back(temp_surface);
        }
        
        for (int k = 0; k < InstalledStations[i].nStrings; k++) {
            
            stations[i].strings.push_back(temp_string);
            
            for (int l = 0; l < InstalledStations[i].VHChannel[k].size(); l++) {
                stations[i].strings[k].antennas.push_back(temp_antenna);
            }
        }
    }
    
    return; 
}

void Detector::PrepareVectorsInstalled(int importedStation) {

    ARA_station temp_station;
    Antenna_string temp;
    Antenna_string temp_string;
    Antenna temp_antenna;
    Surface_antenna temp_surface;

    // prepare vectors
    for (int i = 0; i < params.number_of_stations; i++) {
        stations.push_back(temp_station);
        for (int j = 0; j < InstalledStations[importedStation].nSurfaces; j++) { 
            stations[i].surfaces.push_back(temp_surface);
        }
        for (int k = 0; k < InstalledStations[importedStation].nStrings; k++) {
            stations[i].strings.push_back(temp_string);

            for (int l = 0; l < InstalledStations[importedStation].VHChannel[k].size(); l++) { 
                stations[i].strings[k].antennas.push_back(temp_antenna);
            }
        }
    }

    return;
}

void Detector::SetupInstalledStations(Settings *settings1=nullptr) {

    // This variable needs to include testbed!
    // So if you are trying to say "we have installed TB, A1, A2",
    // then number_of_installed_stations = 3
    int number_of_installed_stations = 7;

    InstalledStations.resize(number_of_installed_stations);

    std::vector < int > Antennas;

    if (InstalledStations.size() > 0) { // Testbed

        // Make string 0        
        Antennas.push_back(4); 
        Antennas.push_back(1);
        InstalledStations[0].VHChannel.push_back(Antennas);
        Antennas.clear();
        
        // Make string 1
        Antennas.push_back(2); 
        Antennas.push_back(7);
        InstalledStations[0].VHChannel.push_back(Antennas); 
        Antennas.clear();
        
        // Make string 2
        Antennas.push_back(6); 
        Antennas.push_back(3);
        InstalledStations[0].VHChannel.push_back(Antennas); 
        Antennas.clear();
        
        // Make string 3
        Antennas.push_back(5); 
        Antennas.push_back(8);
        InstalledStations[0].VHChannel.push_back(Antennas); 
        Antennas.clear();
        
        // Make string 4
        Antennas.push_back(12); 
        Antennas.push_back(9);
        InstalledStations[0].VHChannel.push_back(Antennas); 
        Antennas.clear();
        
        // Make string 5
        Antennas.push_back(14); 
        Antennas.push_back(13);
        InstalledStations[0].VHChannel.push_back(Antennas); 
        Antennas.clear();
        
        // Make string 6
        Antennas.push_back(10);
        InstalledStations[0].VHChannel.push_back(Antennas); 
        Antennas.clear();
        
        // Make string 7
        Antennas.push_back(11);
        InstalledStations[0].VHChannel.push_back(Antennas); 
        Antennas.clear();

        InstalledStations[0].nStrings = InstalledStations[0].VHChannel.size();

        // Make surface antennas
        InstalledStations[0].surfaceChannels.push_back(15);
        InstalledStations[0].surfaceChannels.push_back(16);

        InstalledStations[0].nSurfaces = InstalledStations[0].surfaceChannels.size();

        InstalledStations[0].nChannels = 16;
        InstalledStations[1].nChannelsVH = 14;

    }

    if (InstalledStations.size() > 1) { // Station 1 
        
        if(settings1-> DETECTOR_STATION_ARAROOT==1){ //Build A1 as an ICRR

		        // Make string 0
        	  Antennas.push_back(5); 
            Antennas.push_back(9);
        	  Antennas.push_back(1); 
            Antennas.push_back(13);
        	  InstalledStations[1].VHChannel.push_back(Antennas); 
        	  Antennas.clear();

        	  // Make string 1
        	  Antennas.push_back(6); 
            Antennas.push_back(10);
        	  Antennas.push_back(2); 
            Antennas.push_back(14);
        	  InstalledStations[1].VHChannel.push_back(Antennas); 
        	  Antennas.clear();

        	  // Make string 2
        	  Antennas.push_back(7); 
            Antennas.push_back(11);
        	  Antennas.push_back(3); 
            Antennas.push_back(15);
        	  InstalledStations[1].VHChannel.push_back(Antennas); 
        	  Antennas.clear();

        	  // Make string 3
        	  Antennas.push_back(4); 
            Antennas.push_back(8);
        	  Antennas.push_back(0); 
            Antennas.push_back(12);
        	  InstalledStations[1].VHChannel.push_back(Antennas); 
        	  Antennas.clear();

        	  InstalledStations[1].nStrings = InstalledStations[1].VHChannel.size();

        	  // Make surface antennas
        	  InstalledStations[1].surfaceChannels.push_back(17);
        	  InstalledStations[1].surfaceChannels.push_back(18);
        	  InstalledStations[1].surfaceChannels.push_back(19);
        	  InstalledStations[1].surfaceChannels.push_back(20);

        	  InstalledStations[1].nSurfaces = InstalledStations[1].surfaceChannels.size();

        	  InstalledStations[1].nChannels = 20;
        	  InstalledStations[1].nChannelsVH = 16;

        }

        else{ //Otherwise always build A1 as an ATRI
        

            // Make string 0
            Antennas.push_back(5); 
            Antennas.push_back(13);
        	  Antennas.push_back(1); Antennas.push_back(9);
        	  InstalledStations[1].VHChannel.push_back(Antennas); 
        	  Antennas.clear();

            // Make string 1
            Antennas.push_back(6); Antennas.push_back(14);
            Antennas.push_back(2); Antennas.push_back(10);
            InstalledStations[1].VHChannel.push_back(Antennas); 
            Antennas.clear();

            // Make string 2
            Antennas.push_back(7); Antennas.push_back(15);
            Antennas.push_back(3); Antennas.push_back(11);
            InstalledStations[1].VHChannel.push_back(Antennas); 
            Antennas.clear(); 

            // Make string 3
            Antennas.push_back(4); Antennas.push_back(12);
            Antennas.push_back(0); Antennas.push_back(8);
            InstalledStations[1].VHChannel.push_back(Antennas); 
            Antennas.clear();

            InstalledStations[1].nStrings = InstalledStations[1].VHChannel.size();

            // Make surface antennas
            InstalledStations[1].surfaceChannels.push_back(16);
            InstalledStations[1].surfaceChannels.push_back(17);
            InstalledStations[1].surfaceChannels.push_back(18);
            InstalledStations[1].surfaceChannels.push_back(19);

            InstalledStations[1].nSurfaces = InstalledStations[1].surfaceChannels.size();

            InstalledStations[1].nChannels = 20;
            InstalledStations[1].nChannelsVH = 16;
        }
    }

    if (InstalledStations.size() > 2) { // Station 2

        // Make string 0
        Antennas.push_back(5); Antennas.push_back(13);
        Antennas.push_back(1); Antennas.push_back(9);
        InstalledStations[2].VHChannel.push_back(Antennas); 
        Antennas.clear();

        // Make string 1
        Antennas.push_back(6); Antennas.push_back(14);
        Antennas.push_back(2); Antennas.push_back(10);
        InstalledStations[2].VHChannel.push_back(Antennas); 
        Antennas.clear();

        // Make string 2
        Antennas.push_back(7); Antennas.push_back(15);
        Antennas.push_back(3); Antennas.push_back(11);
        InstalledStations[2].VHChannel.push_back(Antennas); 
        Antennas.clear();
        
        // Make string 3
        Antennas.push_back(4); Antennas.push_back(12);
        Antennas.push_back(0); Antennas.push_back(8);
        InstalledStations[2].VHChannel.push_back(Antennas); 
        Antennas.clear();

        InstalledStations[2].nStrings = InstalledStations[2].VHChannel.size();

        // Make surface antennas
        InstalledStations[2].surfaceChannels.push_back(16);
        InstalledStations[2].surfaceChannels.push_back(17);
        InstalledStations[2].surfaceChannels.push_back(18);
        InstalledStations[2].surfaceChannels.push_back(19);

        InstalledStations[2].nSurfaces = InstalledStations[2].surfaceChannels.size();

        InstalledStations[2].nChannels = 20;
        InstalledStations[2].nChannelsVH = 16;
    }

    if (InstalledStations.size() > 3) { // Station 3
        
        // Make string 0
        Antennas.push_back(5); 
        Antennas.push_back(13);
        Antennas.push_back(1); 
        Antennas.push_back(9);
        InstalledStations[3].VHChannel.push_back(Antennas); 
        Antennas.clear();
        
        // Make string 1
        Antennas.push_back(6); 
        Antennas.push_back(14);
        Antennas.push_back(2); 
        Antennas.push_back(10);
        InstalledStations[3].VHChannel.push_back(Antennas);
        Antennas.clear();
        
        // Make string 2
        Antennas.push_back(7); 
        Antennas.push_back(15);
        Antennas.push_back(3); 
        Antennas.push_back(11);
        InstalledStations[3].VHChannel.push_back(Antennas); 
        Antennas.clear();
        
        // Make string 3
        Antennas.push_back(4); 
        Antennas.push_back(12);
        Antennas.push_back(0); 
        Antennas.push_back(8);
        InstalledStations[3].VHChannel.push_back(Antennas); 
        Antennas.clear();

        InstalledStations[3].nStrings = InstalledStations[3].VHChannel.size();

        // Make surface antennas
        InstalledStations[3].surfaceChannels.push_back(16);
        InstalledStations[3].surfaceChannels.push_back(17);
        InstalledStations[3].surfaceChannels.push_back(18);
        InstalledStations[3].surfaceChannels.push_back(19);

        InstalledStations[3].nSurfaces = InstalledStations[3].surfaceChannels.size();

        InstalledStations[3].nChannels = 20;
        InstalledStations[3].nChannelsVH = 16;
    }

    if (InstalledStations.size() > 4) { // Station 4
        
        // Make string 0
        Antennas.push_back(5); 
        Antennas.push_back(13);
        Antennas.push_back(1); 
        Antennas.push_back(9);
        InstalledStations[4].VHChannel.push_back(Antennas); 
        Antennas.clear();
        
         // Make string 1
        Antennas.push_back(6); 
        Antennas.push_back(14);
        Antennas.push_back(2); 
        Antennas.push_back(10);
        InstalledStations[4].VHChannel.push_back(Antennas);
        Antennas.clear();
        
        // Make string 2
        Antennas.push_back(7); 
        Antennas.push_back(15);
        Antennas.push_back(3); 
        Antennas.push_back(11);
        InstalledStations[4].VHChannel.push_back(Antennas); 
        Antennas.clear();

        // Make string 3
        Antennas.push_back(4); 
        Antennas.push_back(12);
        Antennas.push_back(0); 
        Antennas.push_back(8);
        InstalledStations[4].VHChannel.push_back(Antennas); 
        Antennas.clear();

        InstalledStations[4].nStrings = InstalledStations[4].VHChannel.size();

        // A4 has no surface antennas
        InstalledStations[4].nSurfaces = InstalledStations[4].surfaceChannels.size();

        InstalledStations[4].nChannels = 16;
        InstalledStations[4].nChannelsVH = 16;
    }

    if (InstalledStations.size() > 5) { // Station 5
        
        // Make string 0
        Antennas.push_back(5); 
        Antennas.push_back(13);
        Antennas.push_back(1); 
        Antennas.push_back(9);
        InstalledStations[5].VHChannel.push_back(Antennas); 
        Antennas.clear();
        
        // Make string 1
        Antennas.push_back(6); 
        Antennas.push_back(14);
        Antennas.push_back(2); 
        Antennas.push_back(10);
        InstalledStations[5].VHChannel.push_back(Antennas); 
        Antennas.clear();

        // Make string 2
        Antennas.push_back(7); 
        Antennas.push_back(15);
        Antennas.push_back(3); 
        Antennas.push_back(11);
        InstalledStations[5].VHChannel.push_back(Antennas); 
        Antennas.clear();
        
        // Make string 3
        Antennas.push_back(4); 
        Antennas.push_back(12);
        Antennas.push_back(0); 
        Antennas.push_back(8);
        InstalledStations[5].VHChannel.push_back(Antennas); 
        Antennas.clear();

        InstalledStations[5].nStrings = InstalledStations[5].VHChannel.size();

        // A5 has no surface stations
        InstalledStations[5].nSurfaces = InstalledStations[5].surfaceChannels.size();

        InstalledStations[5].nChannels = 16;
        InstalledStations[5].nChannelsVH = 16;
    }

    if (InstalledStations.size() > 6) { // Phased Array
        
        // Make Phased Array
        Antennas.push_back(9); // PAHpol at Z=-184.8
        Antennas.push_back(8); // PAHpol at Z=-182.8
        Antennas.push_back(7); // PAVpol at Z=-180.8
        Antennas.push_back(6); // PAVpol at Z=-178.8
        Antennas.push_back(4); // PAVpol at Z=-176.7
        Antennas.push_back(3); // PAVpol at Z=-175.7
        Antennas.push_back(2); // PAVpol at Z=-174.7
        Antennas.push_back(1); // PAVpol at Z=-173.7
        Antennas.push_back(0); // PAVpol at Z=-172.7
        InstalledStations[6].VHChannel.push_back(Antennas); 
        Antennas.clear();

        if (settings1->DETECTOR_STATION==1) {
            // No A5 Antennas on the PA DAQ 
            InstalledStations[6].nChannels = 9;
            InstalledStations[6].nChannelsVH = 9;
        }
        else if (settings1->DETECTOR_STATION==2) {
            // ARA05 DAQ off, not connected to PA, only split A5 channel connected
            // Note that numbering of VPol channels is different here from DETECTOR=4
            //   since this is the PA DAQ

            // Make string 3s
            Antennas.push_back(5);// Antennas.push_back(x);
            // Antennas.push_back(11);// Antennas.push_back(x);
            InstalledStations[6].VHChannel.push_back(Antennas); 
            Antennas.clear();

            InstalledStations[6].nChannels = 10;
            InstalledStations[6].nChannelsVH = 10;
        }
        else if (settings1->DETECTOR_STATION==3) {
            // ARA05 DAQ off, only 7 vpols available
            // Note that numbering of VPol channels is different here from DETECTOR=4 
            //   since this is the PA DAQ
            
            // Make string 1
            Antennas.push_back(12);// Antennas.push_back(x);
            Antennas.push_back(13);// Antennas.push_back(x);
            InstalledStations[6].VHChannel.push_back(Antennas); 
            Antennas.clear();

            // Make string 2
            Antennas.push_back(10);// Antennas.push_back(x);
            // Antennas.push_back(x);// Antennas.push_back(x);
            InstalledStations[6].VHChannel.push_back(Antennas); 
            Antennas.clear();
            
            // Make string 3
            Antennas.push_back(5);// Antennas.push_back(x);
            Antennas.push_back(11);// Antennas.push_back(x);
            InstalledStations[6].VHChannel.push_back(Antennas); 
            Antennas.clear();

            // Make string 4
            Antennas.push_back(14);// Antennas.push_back(x);
            Antennas.push_back(15);// Antennas.push_back(x);
            InstalledStations[6].VHChannel.push_back(Antennas); 
            Antennas.clear();

            InstalledStations[6].nChannels = 16;
            InstalledStations[6].nChannelsVH = 16;
        }

        InstalledStations[6].nStrings = InstalledStations[6].VHChannel.size();

        // A5 has no surface stations
        InstalledStations[6].nSurfaces = InstalledStations[6].surfaceChannels.size();
    } // end phased array

    return;
}
    
int Detector::GetChannelfromStringAntenna ( int stationNum, int stringnum, int antennanum){
    
    int ChannelNum;
    if (stationNum < int(InstalledStations.size())){
        if (stringnum < int(InstalledStations[stationNum].VHChannel.size())){
            if (antennanum < int(InstalledStations[stationNum].VHChannel[stringnum].size())){
                ChannelNum = InstalledStations[stationNum].VHChannel[stringnum][antennanum];
                return ChannelNum;
            }
            else {
                cerr << "Invalid request for station channel map: antenna number" << endl;
                return -1;
            }
        }
        else {
            cerr << "Invalid request for station channel map: string number" << endl;
            return -1;
        }
    }
    
    cerr << "Invalid request for station channel map: station number" << endl;
    cout << stationNum << " : " <<  int(InstalledStations.size()) << endl;
    return -1;
}


// more general used function
int Detector::GetChannelfromStringAntenna ( int stationNum, int stringnum, int antennanum, Settings *settings1) {

    int ChannelNum;

    // for the cases when actual installed TestBed stations geom info is in use
    if ( settings1->DETECTOR==3 ) {
        if (stationNum < int(InstalledStations.size())){
            if (stringnum < int(InstalledStations[stationNum].VHChannel.size())){
                if (antennanum < int(InstalledStations[stationNum].VHChannel[stringnum].size())){
                    ChannelNum = InstalledStations[stationNum].VHChannel[stringnum][antennanum];
                    return ChannelNum;
                }
                else {
                    cerr << "Invalid request for station channel map: antenna number - 3" << endl;
                    return -1;
                }
            }
            else {
                cerr << "Invalid request for station channel map: string number" << endl;
                return -1;
            }
        }
        else {
            cerr << "Invalid request for station channel map: station number" << endl;
            cout << stationNum << " : " <<  int(InstalledStations.size()) << endl;
            return -1;
        }
    }

    else if(settings1->DETECTOR==4){
        int stationId=settings1->DETECTOR_STATION;
        if (stationId < int(InstalledStations.size())){
            if (stringnum < int(InstalledStations[stationId].VHChannel.size())){
                if (antennanum < int(InstalledStations[stationId].VHChannel[stringnum].size())){
                    ChannelNum = InstalledStations[stationId].VHChannel[stringnum][antennanum];
                    return ChannelNum+1;
                }
                else {
                    cerr << "Invalid request for station channel map: antenna number - 4" << endl;
                    return -1;
                }
            }
            else {
                cerr << "Invalid request for station channel map: string number" << endl;
                return -1;
            }
        }
        else {
            cerr << "Invalid request for station channel map: station number" << endl;
            cout << stationNum << " : " <<  int(InstalledStations.size()) << endl;
            return -1;
        }
    }
    // for Phased Array detector modes
    else if (settings1->DETECTOR==5) {
        int stationId=6;
        if (stationId < int(InstalledStations.size())){
            if (stringnum < int(InstalledStations[stationId].VHChannel.size())){
                if (antennanum < int(InstalledStations[stationId].VHChannel[stringnum].size())){
                    ChannelNum = InstalledStations[stationId].VHChannel[stringnum][antennanum];
                    return ChannelNum+1;
                }
                else {
                    cerr << "Invalid request for station channel map: antenna number - 5" << endl;
                    return -1;
                }
            }
            else {
                cerr << "Invalid request for station channel map: string number" << endl;
                return -1;
            }
        }
        else {
            cerr << "Invalid request for station channel map: station number" << endl;
            cout << stationNum << " : " <<  int(InstalledStations.size()) << endl;
            return -1;
        }
    }
    // if only ideal stations are in use and also installed ARA1a (use ARA1a ch mapping for now)
    else {
        if (stringnum < int(InstalledStations[1].VHChannel.size())){
            if (antennanum < int(InstalledStations[1].VHChannel[stringnum].size())){
                ChannelNum = InstalledStations[1].VHChannel[stringnum][antennanum];
                return ChannelNum;
            }
            else {
                cerr << "Invalid request for station channel map: antenna number - test" << endl;
                return -1;
            }
        }
    }
    // we can add new case when mixed installed and ideal stations case later

    return -1; // if we get to here something broke
}

void Detector::GetSSAfromChannel ( int stationID, int channelNum, int * antennaNum, int * stringNum) {
    
    *stringNum = -1;
    *antennaNum = -1;
    for (int i = 0; i < int(InstalledStations[stationID].VHChannel.size()); i++){
        for (int j = 0; j < int(InstalledStations[stationID].VHChannel[i].size()); j++){
            if (channelNum == InstalledStations[stationID].VHChannel[i][j]){
                *stringNum = i;
                *antennaNum = j;
            }
        }
    }
    
    if (*stringNum == -1) {
        cerr << "No string/antenna matches the channel number" << endl;
    }   
 
    return;
}


void Detector::GetSSAfromChannel(int stationID, int channelNum, int * antennaNum, int * stringNum, Settings * settings1) {

    * stringNum = -1;
    * antennaNum = -1;

    // for the cases when actual installed TestBed stations geom info is in use
    if (settings1 -> DETECTOR == 3) {
        for (int i = 0; i < int(InstalledStations[stationID].VHChannel.size()); i++) {
            for (int j = 0; j < int(InstalledStations[stationID].VHChannel[i].size()); j++) {
                if (channelNum == InstalledStations[stationID].VHChannel[i][j]) {
                    * stringNum = i;
                    * antennaNum = j;
                }
            }
        }

        if ( * stringNum == -1) { 
            cerr << "No string/antenna matches the channel number" << endl;
        }
    } 
    else if (settings1 -> DETECTOR == 4) {

        for (int i = 0; i < int(InstalledStations[stationID].VHChannel.size()); i++) {
            for (int j = 0; j < int(InstalledStations[stationID].VHChannel[i].size()); j++) {
                if (channelNum == InstalledStations[stationID].VHChannel[i][j]) {
                    * stringNum = i;
                    * antennaNum = j;
                }
            }
        }

        if ( * stringNum == -1) 
            cerr << "No string/antenna matches the channel number" << endl;

    } 
    else if (settings1 -> DETECTOR == 5) {
        stationID=6; // Force the funciton to use phased array and not the provided stationID

        for (int i = 0; i < int(InstalledStations[stationID].VHChannel.size()); i++) {
            for (int j = 0; j < int(InstalledStations[stationID].VHChannel[i].size()); j++) {
                if (channelNum == InstalledStations[stationID].VHChannel[i][j]) {
                    * stringNum = i;
                    * antennaNum = j;
                }
            }
        }

        if ( * stringNum == -1) { 
            cerr << "No string/antenna matches the channel number" << endl;
        }
    }
    // if only ideal stations are in use and also installed ARA1a (use ARA1a ch mapping for now)
    else {

        for (int i = 0; i < int(InstalledStations[1].VHChannel.size()); i++) {
            for (int j = 0; j < int(InstalledStations[1].VHChannel[i].size()); j++) {
                if (channelNum == InstalledStations[1].VHChannel[i][j]) {
                    * stringNum = i;
                    * antennaNum = j;
                }
            }
        }

        if ( * stringNum == -1) {
            cerr << "No string/antenna matches the channel number" << endl;
        }
    }

    return;
}


#ifdef ARA_UTIL_EXISTS

void Detector::UseAntennaInfo(int stationNum, Settings *settings1){
    
    AraGeomTool *araGeom = new AraGeomTool();

    if (stationNum == 0) { 
        params.TestBed_BH_Mean_delay = 0.;
    }    

    for ( int chan = 1; chan < InstalledStations[stationNum].nChannels+1; chan++){
        
        double avgX, avgY;
        
        int antennaNum, stringNum;
        GetSSAfromChannel(stationNum, chan, &antennaNum, &stringNum, settings1);
	
        if (araGeom->getStationInfo(stationNum, settings1->DETECTOR_YEAR)->fAntInfo[chan-1].polType != AraAntPol::kSurface){

            stations[stationNum].strings[stringNum].antennas[antennaNum].SetX(stations[stationNum].GetX()+araGeom->getStationInfo(stationNum, settings1->DETECTOR_YEAR)->fAntInfo[chan-1].antLocation[0]);
            stations[stationNum].strings[stringNum].antennas[antennaNum].SetY(stations[stationNum].GetY()+araGeom->getStationInfo(stationNum, settings1->DETECTOR_YEAR)->fAntInfo[chan-1].antLocation[1]);
            stations[stationNum].strings[stringNum].antennas[antennaNum].SetZ(araGeom->getStationInfo(stationNum, settings1->DETECTOR_YEAR)->fAntInfo[chan-1].antLocation[2]);
            
            //set polarization to match the deployed information
            stations[stationNum].strings[stringNum].antennas[antennaNum].type = int(araGeom->getStationInfo(stationNum, settings1->DETECTOR_YEAR)->fAntInfo[chan-1].polType);  
            
            stations[stationNum].strings[stringNum].SetX(stations[stationNum].GetX()+araGeom->getStationInfo(stationNum, settings1->DETECTOR_YEAR)->fAntInfo[chan-1].antLocation[0]);
            stations[stationNum].strings[stringNum].SetY(stations[stationNum].GetY()+araGeom->getStationInfo(stationNum, settings1->DETECTOR_YEAR)->fAntInfo[chan-1].antLocation[1]);
            
            if ( params.antenna_orientation == 0 ) {     // all borehole antennas facing same x
                stations[stationNum].strings[stringNum].antennas[antennaNum].orient = 0;
            }
            else if ( params.antenna_orientation == 1 ) {   // borehole antennas one next facing different way
                if ( stringNum==0||stringNum==3 ) {
                    if ( antennaNum==0||antennaNum==1 ) { 
                        stations[stationNum].strings[stringNum].antennas[antennaNum].orient = 0;
                    }
                    else { 
                        stations[stationNum].strings[stringNum].antennas[antennaNum].orient = 1;
                    }
                }
                else {
                    if ( antennaNum==0||antennaNum==1 ) { 
                        stations[stationNum].strings[stringNum].antennas[antennaNum].orient = 1;
                    }
                    else { 
                        stations[stationNum].strings[stringNum].antennas[antennaNum].orient = 0;
                    }
                }
                
            } //end orientation selection


            // put DAQ channel type 
            if (araGeom->getStationInfo(stationNum, settings1->DETECTOR_YEAR)->fAntInfo[chan-1].daqChanType == AraDaqChanType::kDisconeChan) { // BH chs
                stations[stationNum].strings[stringNum].antennas[antennaNum].DAQchan = 0;
            }
            else if (araGeom->getStationInfo(stationNum, settings1->DETECTOR_YEAR)->fAntInfo[chan-1].daqChanType == AraDaqChanType::kBatwingChan) { // not BH chs
                stations[stationNum].strings[stringNum].antennas[antennaNum].DAQchan = 1;
            }

            cout << "Borehole ch: " << chan << " station: " << stationNum << " string: " << stringNum 
                 << " ant: " << antennaNum << " Type: " << stations[stationNum].strings[stringNum].antennas[antennaNum].type 
                 << endl;
            
            if (stationNum == 0) {

                params.TestBed_Ch_delay[chan-1] = araGeom->getStationInfo(stationNum, settings1->DETECTOR_YEAR)->fAntInfo[chan-1].debugTotalCableDelay;
                params.TestBed_Ch_delay_bin[chan-1] = params.TestBed_Ch_delay[chan-1]/(settings1->TIMESTEP * 1.e9); // change TIMESTEP s to ns
                if (chan<9) {
                    params.TestBed_BH_Mean_delay += params.TestBed_Ch_delay[chan-1];
                }
  
                // give manual delay time for BH chs (for TestBed)
                if (chan == 2) {
                    stations[stationNum].strings[stringNum].antennas[antennaNum].manual_delay = 50.; // additional delay in ns
                }
                else if (chan == 3) { 
                    stations[stationNum].strings[stringNum].antennas[antennaNum].manual_delay = -10.; // additional delay in ns
                }
                else if (chan == 4) { 
                    stations[stationNum].strings[stringNum].antennas[antennaNum].manual_delay = 20.; // additional delay in ns
                }
                else if (chan == 5) { 
                    stations[stationNum].strings[stringNum].antennas[antennaNum].manual_delay = 30.; // additional delay in ns
                }
                else if (chan == 6) { 
                    stations[stationNum].strings[stringNum].antennas[antennaNum].manual_delay = 20.; // additional delay in ns
                }
                else if (chan == 7) { 
                    stations[stationNum].strings[stringNum].antennas[antennaNum].manual_delay = -10.; // additional delay in ns
                }
                else if (chan == 8) { 
                    stations[stationNum].strings[stringNum].antennas[antennaNum].manual_delay = 10.; // additional delay in ns
                }
                else { 
                    stations[stationNum].strings[stringNum].antennas[antennaNum].manual_delay = 0.;
                }
            }
            else {
                stations[stationNum].strings[stringNum].antennas[antennaNum].manual_delay = 0.;// no manual delay for other stations (not known yet)
            }
  
            // set manual delay bin
            stations[stationNum].strings[stringNum].antennas[antennaNum].manual_delay_bin = stations[stationNum].strings[stringNum].antennas[antennaNum].manual_delay / (settings1->TIMESTEP * 1.e9);

        }// end polarization (antenna type) selection
        else {
            
            int antPolNum = araGeom->getStationInfo(stationNum, settings1->DETECTOR_YEAR)->fAntInfo[chan-1].antPolNum;
            // set surface antenna postions
            
            stations[stationNum].surfaces[antPolNum].SetX( stations[stationNum].GetX()+araGeom->getStationInfo(stationNum, settings1->DETECTOR_YEAR)->fAntInfo[chan-1].antLocation[0]);
            stations[stationNum].surfaces[antPolNum].SetY( stations[stationNum].GetY()+araGeom->getStationInfo(stationNum, settings1->DETECTOR_YEAR)->fAntInfo[chan-1].antLocation[1]);
            
        }
    } // end channel loop
    
    if (stationNum == 0) {
        params.TestBed_BH_Mean_delay /= 8.;
        params.TestBed_BH_Mean_delay_bin = params.TestBed_BH_Mean_delay/(settings1->TIMESTEP * 1.e9); // change TIMESTEP s to ns

        params.TestBed_WFtime_offset_ns = -20.;
    }

    return;    
}
#endif

#ifdef ARA_UTIL_EXISTS

void Detector::ImportStationInfo(Settings *settings1, int StationIndex, int StationID){
    
    AraGeomTool *araGeom = new AraGeomTool();

    int StationID_AraRoot = settings1->DETECTOR_STATION_ARAROOT;
    
    if (StationID == 0) { 
        params.TestBed_BH_Mean_delay = 0.;
    }    

    std::cout<<"InstalledStations[StationID].nChannels is "<<InstalledStations[StationID].nChannels<<std::endl;
    for ( int chan = 0; chan < InstalledStations[StationID].nChannels; chan++){
        
        int antId;
        if (StationID == 0) { 
            antId = chan+1; 
        }
        else {
            antId = chan;
        } 

        double avgX;
        double avgY;
        
        int antennaNum, stringNum;
        GetSSAfromChannel(StationID, chan, &antennaNum, &stringNum, settings1);

        if (araGeom->getStationInfo(StationID_AraRoot, settings1->DETECTOR_YEAR)->fAntInfo[antId].polType != AraAntPol::kSurface){

            stations[StationIndex].strings[stringNum].antennas[antennaNum].SetX(stations[StationIndex].GetX()+araGeom->getStationInfo(StationID_AraRoot, settings1->DETECTOR_YEAR)->fAntInfo[antId].antLocation[0]);
            stations[StationIndex].strings[stringNum].antennas[antennaNum].SetY(stations[StationIndex].GetY()+araGeom->getStationInfo(StationID_AraRoot, settings1->DETECTOR_YEAR)->fAntInfo[antId].antLocation[1]);
            stations[StationIndex].strings[stringNum].antennas[antennaNum].SetZ(araGeom->getStationInfo(StationID_AraRoot, settings1->DETECTOR_YEAR)->fAntInfo[antId].antLocation[2]);

            //set polarization to match the deployed information
            stations[StationIndex].strings[stringNum].antennas[antennaNum].type = int(araGeom->getStationInfo(StationID_AraRoot, settings1->DETECTOR_YEAR)->fAntInfo[antId].polType);  

            stations[StationIndex].strings[stringNum].SetX(stations[StationIndex].GetX()+araGeom->getStationInfo(StationID_AraRoot, settings1->DETECTOR_YEAR)->fAntInfo[antId].antLocation[0]);
            stations[StationIndex].strings[stringNum].SetY(stations[StationIndex].GetY()+araGeom->getStationInfo(StationID_AraRoot, settings1->DETECTOR_YEAR)->fAntInfo[antId].antLocation[1]);
              
            if ( params.antenna_orientation == 0 ) {     // all borehole antennas facing same x
                stations[StationIndex].strings[stringNum].antennas[antennaNum].orient = 0;
            }
            else if ( params.antenna_orientation == 1 ) {   // borehole antennas one next facing different way
                if ( stringNum==0||stringNum==3 ) {
                    if ( antennaNum==0||antennaNum==1 ) { 
                        stations[StationIndex].strings[stringNum].antennas[antennaNum].orient = 0;
                    }
                    else { 
                        stations[StationIndex].strings[stringNum].antennas[antennaNum].orient = 1;
                    }
                }
                else {
                    if ( antennaNum==0||antennaNum==1 ) { 
                        stations[StationIndex].strings[stringNum].antennas[antennaNum].orient = 1;
                    }
                    else {
                        stations[StationIndex].strings[stringNum].antennas[antennaNum].orient = 0;
                    }
                }
    
            } //end orientation selection


            // put DAQ channel type 
            if (araGeom->getStationInfo(StationID_AraRoot, settings1->DETECTOR_YEAR)->fAntInfo[antId].daqChanType == AraDaqChanType::kDisconeChan) {  // BH chs
                stations[StationIndex].strings[stringNum].antennas[antennaNum].DAQchan = 0;
            }
            else if (araGeom->getStationInfo(StationID_AraRoot, settings1->DETECTOR_YEAR)->fAntInfo[antId].daqChanType == AraDaqChanType::kBatwingChan) {  // not BH chs
                stations[StationIndex].strings[stringNum].antennas[antennaNum].DAQchan = 1;
            }

            cout << "Borehole ch: " << chan << " inserted station: " << StationIndex << " station: " << StationID 
                 << " string: " << stringNum << " ant: " << antennaNum << " Type: " << stations[StationIndex].strings[stringNum].antennas[antennaNum].type 
                 << endl;

            if (StationID == 0) {

                params.TestBed_Ch_delay[chan] = araGeom->getStationInfo(StationID_AraRoot, settings1->DETECTOR_YEAR)->fAntInfo[antId].debugTotalCableDelay;
                params.TestBed_Ch_delay_bin[chan] = params.TestBed_Ch_delay[chan]/(settings1->TIMESTEP * 1.e9); // change TIMESTEP s to ns
                if (chan<8) { 
                    params.TestBed_BH_Mean_delay += params.TestBed_Ch_delay[chan];
                }

                // give manual delay time for BH chs (for TestBed)
                if (chan == 1) { 
                    stations[StationIndex].strings[stringNum].antennas[antennaNum].manual_delay = 50.; // additional delay in ns
                }
                else if (chan == 2) { 
                    stations[StationIndex].strings[stringNum].antennas[antennaNum].manual_delay = -10.; // additional delay in ns
                }
                else if (chan == 3) { 
                    stations[StationIndex].strings[stringNum].antennas[antennaNum].manual_delay = 20.; // additional delay in ns
                }
                else if (chan == 4) { 
                    stations[StationIndex].strings[stringNum].antennas[antennaNum].manual_delay = 30.; // additional delay in ns
                }
                else if (chan == 5) { 
                    stations[StationIndex].strings[stringNum].antennas[antennaNum].manual_delay = 20.; // additional delay in ns
                }
                else if (chan == 6) {
                    stations[StationIndex].strings[stringNum].antennas[antennaNum].manual_delay = -10.; // additional delay in ns
                }
                else if (chan == 7) {
                    stations[StationIndex].strings[stringNum].antennas[antennaNum].manual_delay = 10.; // additional delay in ns
                }
                else {
                    stations[StationIndex].strings[stringNum].antennas[antennaNum].manual_delay = 0.;
                }
            }
            else {
                stations[StationIndex].strings[stringNum].antennas[antennaNum].manual_delay = 0.;// no manual delay for other stations (not known yet)
            }

            // set manual delay bin
            stations[StationIndex].strings[stringNum].antennas[antennaNum].manual_delay_bin = stations[StationIndex].strings[stringNum].antennas[antennaNum].manual_delay / (settings1->TIMESTEP * 1.e9);

        }// end polarization (antenna type) selection
        else {
            
            int antPolNum = araGeom->getStationInfo(StationID_AraRoot, settings1->DETECTOR_YEAR)->fAntInfo[antId].antPolNum;
            // set surface antenna postions
            
            stations[StationIndex].surfaces[antPolNum].SetX( stations[StationIndex].GetX()+araGeom->getStationInfo(StationID_AraRoot, settings1->DETECTOR_YEAR)->fAntInfo[antId].antLocation[0]);
            stations[StationIndex].surfaces[antPolNum].SetY( stations[StationIndex].GetY()+araGeom->getStationInfo(StationID_AraRoot, settings1->DETECTOR_YEAR)->fAntInfo[antId].antLocation[1]);
            
        }
        
    } // end channel loop
    
    if (StationID == 0) {
        params.TestBed_BH_Mean_delay /= 8.;
        params.TestBed_BH_Mean_delay_bin = params.TestBed_BH_Mean_delay/(settings1->TIMESTEP * 1.e9); // change TIMESTEP s to ns
        params.TestBed_WFtime_offset_ns = -20.;
    }

    return;
}
#endif




void Detector::SetupIdealStations(){
        
    IdealStations.resize(2);
    
    std::vector < int > Antennas;
    
    if (IdealStations.size() > 1){ // Station 1
        int stationID = 1;
        IdealStations[stationID].nChannels = 20;
        IdealStations[stationID].nChannelsVH = 16;
        
        Antennas.push_back(5);
        Antennas.push_back(9);
        Antennas.push_back(1);
        Antennas.push_back(17);
        IdealStations[stationID].VHChannel.push_back(Antennas); // Make string 0
        Antennas.clear();

        Antennas.push_back(6);
        Antennas.push_back(10);
        Antennas.push_back(2);
        Antennas.push_back(18);
        IdealStations[stationID].VHChannel.push_back(Antennas); // Make string 1
        Antennas.clear();

        Antennas.push_back(7);
        Antennas.push_back(11);
        Antennas.push_back(3);
        Antennas.push_back(19);
        IdealStations[stationID].VHChannel.push_back(Antennas); // Make string 2
        Antennas.clear();

        Antennas.push_back(8);
        Antennas.push_back(12);
        Antennas.push_back(4);
        Antennas.push_back(20);
        IdealStations[stationID].VHChannel.push_back(Antennas); // Make string 3
        Antennas.clear();
        
        IdealStations[stationID].nStrings = IdealStations[stationID].VHChannel.size();

        IdealStations[stationID].surfaceChannels.push_back(13);
        IdealStations[stationID].surfaceChannels.push_back(14);
        IdealStations[stationID].surfaceChannels.push_back(15);
        IdealStations[stationID].surfaceChannels.push_back(16);
        
        IdealStations[stationID].nSurfaces = IdealStations[stationID].surfaceChannels.size();
        
        Antennas.push_back(0);
        Antennas.push_back(1);
        Antennas.push_back(2);
        Antennas.push_back(3);
        IdealStations[stationID].VHID.push_back(Antennas); // Make string 0
        Antennas.clear();

        Antennas.push_back(4);
        Antennas.push_back(5);
        Antennas.push_back(6);
        Antennas.push_back(7);
        IdealStations[stationID].VHID.push_back(Antennas); // Make string 1
        Antennas.clear();
        
        Antennas.push_back(8);
        Antennas.push_back(9);
        Antennas.push_back(10);
        Antennas.push_back(11);
        IdealStations[stationID].VHID.push_back(Antennas); // Make string 2
        Antennas.clear();
        
        Antennas.push_back(12);
        Antennas.push_back(13);
        Antennas.push_back(14);
        Antennas.push_back(15);
        IdealStations[stationID].VHID.push_back(Antennas); // Make string 3
        Antennas.clear();
                
        IdealStations[stationID].surfaceID.push_back(0);
        IdealStations[stationID].surfaceID.push_back(1);
        IdealStations[stationID].surfaceID.push_back(2);
        IdealStations[stationID].surfaceID.push_back(3);
        
        for (int BHAntID = 0; BHAntID < IdealStations[stationID].nChannelsVH; BHAntID++){
             for (int i = 0; i < IdealStations[stationID].VHID.size(); i++){
                for (int j = 0; j < IdealStations[stationID].VHID[i].size(); j++){
                     if (IdealStations[stationID].VHID[i][j] == BHAntID){
                         IdealStations[stationID].IDString.push_back(i);
                         IdealStations[stationID].IDAntenna.push_back(j);
                     }
                 }
             }
        }
        for (int surfAntID = 0; surfAntID < IdealStations[stationID].nSurfaces; surfAntID++){
            for (int i = 0; i < IdealStations[stationID].surfaceID.size(); i++){
                if (IdealStations[stationID].surfaceID[i] == surfAntID) {
                    IdealStations[stationID].IDSurface.push_back(i);
                }
            }
        }
    }    

    return;
}

int Detector::getStringfromArbAntID( int stationID, int ant_ID){

    for (int i = 0; i < stations[stationID].strings.size(); i++){
        if (ant_ID < stations[stationID].strings[i].antennas.size()) { 
            return i;
        }
        else {
            ant_ID = ant_ID - stations[stationID].strings[i].antennas.size();
        }
    }

    throw runtime_error("Detector::getStringfromArbAntID - you've reached a place where a return statement is missing. Can you fix it?");    
}

int Detector::getAntennafromArbAntID( int stationID, int ant_ID){
    
    for (int i = 0; i < stations[stationID].strings.size(); i++){
        if (ant_ID < stations[stationID].strings[i].antennas.size()) { 
            return ant_ID;
        }
        else {
            ant_ID = ant_ID - stations[stationID].strings[i].antennas.size();
        }
    }
    
    throw runtime_error("Detector:::getAntennafromArbAntID - you've reached a place where a return statement is missing. Can you fix it?");    
}

//TODO:  Need to retool the arguments of this to use the Settings parameters for Vpol, Vpol_top, HPol, and Tx.
inline void Detector::ReadImpedance(string filename, vector<double> *TempRealImpedance, vector<double> *TempImagImpedance) {

    // this is really dumb but were gonna assume all the impedances have the same frequency
    // binning and just rewrite this every time a file is read-in. seems okay for now 
    // and i just don't have the time, someone make this better one day -- MSM 2/18/25
    impFreq.clear();
    
    ifstream NecOut( filename.c_str() );
    string line;
    int idx = 0; 
    if ( NecOut.is_open() ) {
        getline (NecOut, line); //gets first line to skip header
        
        getline (NecOut, line); //gets first line of data 
        while (NecOut.good() ) {
          
            //put line into a string stream
            stringstream ss(line);

            // break line up into each of its words (i.e. strings separated by whitespace)
            string buff;
            vector<string> words;
            while(ss >> buff) { // >> skips whitespace and just goes to the next word
                words.push_back(buff);
            }

            if(words.size() != 3) {
                throw runtime_error("Impedance file not formatted properly! "+filename);           
            }

            impFreq.push_back(stod(words[0]));
            TempRealImpedance->push_back(stod(words[1]));
            TempImagImpedance->push_back(stod(words[2]));

            getline (NecOut, line); //Gets next line of data 
            idx++;
          
        }// end while NecOut.good

        NecOut.close();
    }// end if file open    

}//ReadImpedance


double Detector::GetSplitterFactor(Settings *settings) {
  // Get splitter/attenutation factor for the digitizer path for this station
  // AraSim default had factor of 1/sqrt(2), whereas A1-3 have a 3.4 dB factor and A4-5 have a 1.4 dB factor.
  // See relevant spec sheet for A1-3 (3.4 is rough value in band) https://aradocs.wipac.wisc.edu/cgi-bin/DocDB/ShowDocument?docid=3509
  // See talk by Brian discussing splitter factors: https://aradocs.wipac.wisc.edu/cgi-bin/DocDB/ShowDocument?docid=2751

  double factor; 
 
  //Case for simulating real ARA Stations 0 (testbed), A1, A2, and A3.
  if (settings->DETECTOR == 4 and settings->DETECTOR_STATION < 4) { 
      factor = sqrt(pow(10,-0.34));
  }
  //Case for simulating real ARA Stations A4 and A5 (non phased array).
  else if (settings->DETECTOR == 4 and settings->DETECTOR_STATION >= 4) { 
      factor = sqrt(pow(10,-0.14));
  }
  //Case for Phased Array implementation by Abby Bishop. 
  else if (settings->DETECTOR == 5) { 
      factor = 1;
  }
  //Final case where if none of the above are satisfied, it defaults to the historical 1/sqrt(2)
  else { 
      factor = 1/sqrt(2);
  }

  // REPLICATE_2024_SPLITTER: 2024 AraSim used the inverse, 1/sqrt(10^-0.34) and 1/sqrt(10^-0.14), for A1-5
  if (settings->REPLICATE_2024_SPLITTER > 0 && settings->DETECTOR == 4) {
      factor = 1./factor;
  }

  return factor;
}

std::string Detector::StationDataFile(const std::string &rel, bool replicate) {
    const std::string base = std::string(getenv("ARA_SIM_DIR")) + "/data/";
    const std::string current = base + rel, old = base + "replication_2024/" + rel;
    auto exists = [](const std::string &p) { std::ifstream f(p); return f.good(); };
    if (replicate && exists(old)) {
        return old;
    }
    if (!exists(current) && exists(old)) {
        cerr << "NOTE: " << rel << " is not in the current data; using the 2024 copy " << old << endl;
        return old;
    }
    return current;
}

void Detector::clear_useless(){

    Freq.clear();
    Vgain.clear();
    Vphase.clear();
    transV_databin.clear();
    Freq.clear();
    VgainTop.clear();
    VphaseTop.clear();
    transVTop_databin.clear();
    Freq.clear();
    Hgain.clear();
    Hphase.clear();
    transH_databin.clear();
    TxFreq.clear();
    Txgain.clear();
    Txphase.clear();

    amplifierNoiseFig_ch.clear();
    amplifierNoiseFig_ch.shrink_to_fit();

    fdiode_real_databin.clear();
    fdiode_real_databin.shrink_to_fit();

    NoiseFig_databin_ch.clear();
    NoiseFig_databin_ch.shrink_to_fit();

    rayleighFits_DeepStation_values.clear();
    rayleighFits_DeepStation_frequencies.clear();

    PreampGain_databin.clear();
    PreampGain_databin.shrink_to_fit();

    FilterGain_databin.clear();
    FilterGain_databin.shrink_to_fit();

    fdiode_real_double.clear();
    fdiode_real_double.shrink_to_fit();

    FOAMGain_databin.clear();
    FOAMGain_databin.shrink_to_fit();

    ElectGain.clear();
    ElectGain.shrink_to_fit();

    fdiode_real.clear();
    fdiode_real.shrink_to_fit();

    NoiseFig_freq.clear();
    NoiseFig_freq.shrink_to_fit();

    trans_freq.clear();
    trans_freq.shrink_to_fit();

    freq_forfft.clear();
    freq_forfft.shrink_to_fit();

    NoiseFig_ch.clear();
    NoiseFig_ch.shrink_to_fit();

    ElectPhase.clear();
    ElectPhase.shrink_to_fit();

    PreampGain_NFOUR.clear();
    PreampGain_NFOUR.shrink_to_fit();

    FilterGain_NFOUR.clear();
    FilterGain_NFOUR.shrink_to_fit();

    FOAMGain_NFOUR.clear();
    FOAMGain_NFOUR.shrink_to_fit();

    diode_real.clear();
    diode_real.shrink_to_fit();

    PreampGain.clear();
    PreampGain.shrink_to_fit();

    FilterGain.clear();
    FilterGain.shrink_to_fit();

    FOAMGain.clear();
    FOAMGain.shrink_to_fit();

    if (icemodel) {
        icemodel->clear_useless();
    }

}

Detector::~Detector() {
}



