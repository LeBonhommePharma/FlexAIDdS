#include "flexaid.h"
#include "fileio.h"

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <cstring>

/*****************************************************************************
 * SUBROUTINE read_lig reads the ligand information from the input file 
 *****************************************************************************/
void read_lig(FA_Global* FA,atom** atoms,resid** residue,char ligfile[]){

	FILE *infile_ptr;        /* pointer to PDB file */
	char buffer[MAX_PATH__*2]; /* input line from PDB file */
	char field[7];           /* 6 letter field name, e.g. HETATM or ATOM */
	//char input_file[20];   /* input file name */
	char bufnul[30];         /* dumb string to read input strings */
	int  i,j,k,l;            /* dumb counter */
	int  flag;               /* a simple flag */
	char icfile[MAX_PATH__] = {}; /* IC filename */
	//char anam[5];          /* temporary atom name */
	char rnam[4];            /* temporary residue name */
	//int  type;             /* temporary atom type */
	//char num_char[7];      /* string to read integer */
	//int  rec[3];           /* temporary array for atom reconstruction data */
	//int  opt[2];           /* temporary array for reading optimization data*/
	//char chain;
	int  list[MAX_ATM_HET];  /* array for atoms to be reconstructed */
	int  natm;               /* total number of entries in list */
	char help[10];
	int fdih;
	int nfdih;

	int bondlist[MAX_ATM_HET];
	int neighbours[MAX_ATM_HET];
	int nbonded;

	int **altfdih; //array used to set shift atoms
	char* pch;
	//int prot_latm_num;  
  
 
	FA->optres = (OptRes*)malloc(FA->MIN_OPTRES*sizeof(OptRes));
	if(!FA->optres){
		fprintf(stderr,"ERROR: Could not allocate memory for optres (ligand)\n");
		Terminate(2);
	}
	FA->MIN_OPTRES++;

	flag=0;
	FA->num_het=0;
	FA->num_het_atm=0;


	//prot_latm_num=(*atoms)[atm_cnt].number;
	//printf("prot_latm_num=%d\n",prot_latm_num);
	//PAUSE;
	//printf("ligfile=<%s>\n",ligfile);
	//PAUSE;

	infile_ptr=NULL;
	if (!OpenFile_B(ligfile,"r",&infile_ptr))
		Terminate(8);
 
  
	const int ic_written = std::snprintf(icfile, sizeof(icfile), "%s", ligfile);
	if (ic_written < 0 || static_cast<std::size_t>(ic_written) >= sizeof(icfile)) {
		fprintf(stderr, "ERROR: ligand file path too long for IC buffer: %s\n", ligfile);
		CloseFile_B(&infile_ptr, "r");
		Terminate(8);
	}
	pch = strstr(icfile, ".inp");
  
	if (pch != NULL) {
		const std::size_t prefix_len = static_cast<std::size_t>(pch - icfile);
		const std::size_t rem = sizeof(icfile) - prefix_len;
		const int n = std::snprintf(pch, rem, ".ic");
		if (n < 0 || static_cast<std::size_t>(n) >= rem) {
			fprintf(stderr, "ERROR: IC file path truncated for: %s\n", ligfile);
			CloseFile_B(&infile_ptr, "r");
			Terminate(8);
		}
		//printf("icfile = %s\n", icfile);
	} else {
		icfile[0] = '\0';
	}
  

	altfdih = (int**)malloc(FA->MIN_FLEX_BONDS*sizeof(int*));
	if(!altfdih){
		fprintf(stderr,"ERROR: memory allocation failed for altfdih.\n");
		CloseFile_B(&infile_ptr, "r");
		Terminate(2);
	}
	for(i=0;i<FA->MIN_FLEX_BONDS;i++){
		altfdih[i] = (int*)malloc(3*sizeof(int));
		if(!altfdih[i]){
			fprintf(stderr,"ERROR: memory allocation failed for altfdih[%d].\n",i);
			for (j = 0; j < i; ++j) free(altfdih[j]);
			free(altfdih);
			CloseFile_B(&infile_ptr, "r");
			Terminate(2);
		}
	}

	auto free_altfdih = [&]() {
		if (altfdih) {
			for (int idx = 0; idx < FA->MIN_FLEX_BONDS; ++idx) {
				free(altfdih[idx]);
			}
			free(altfdih);
			altfdih = nullptr;
		}
	};

	constexpr int het_cap = static_cast<int>(sizeof(FA->het_res) / sizeof(FA->het_res[0]));

	while (fgets(buffer, sizeof(buffer),infile_ptr)!=NULL){
		std::size_t blen = std::strlen(buffer);
		while (blen > 0 && (buffer[blen - 1] == '\n' || buffer[blen - 1] == '\r')) {
			buffer[--blen] = '\0';
		}
		if (blen < 6) continue;
    
		/*
		  01234567890123456789012345678901234567890123456789
		  HETTYP9000210  O12 m 900009000390004    0
		*/
		for (i=0;i<6;i++){field[i]=buffer[i];}
		field[6]='\0';
    
		// set residue.name residue.number and residue.chn
		if(strcmp(field,"RESIDU") == 0){
			if (blen < 17) {
				fprintf(stderr, "WARNING: skipping short RESIDU line (length %zu < 17) in %s.\n",
				        blen, ligfile);
				continue;
			}
			if (FA->num_het + 1 >= het_cap) {
				fprintf(stderr, "ERROR: too many HET groups in ligand file (max %d): %s\n",
				        het_cap - 1, ligfile);
				free_altfdih();
				CloseFile_B(&infile_ptr, "r");
				Terminate(2);
			}
			for(i=0;i<=2;i++){rnam[i]=buffer[i+7];}
			rnam[3]='\0';
			FA->res_cnt++;
      
			if(FA->res_cnt==FA->MIN_NUM_RESIDUE){
				//printf("reallocating memory for residue\n");

				FA->MIN_NUM_RESIDUE++;

				(*residue) = (resid*)realloc((*residue),FA->MIN_NUM_RESIDUE*sizeof(resid));
				if(!(*residue)) {
					fprintf(stderr,"ERROR: memory allocation error for residue.\n");
					free_altfdih();
					CloseFile_B(&infile_ptr, "r");
					Terminate(2);
				}

				// sizeof(resid), not sizeof(residue): the latter is the resid**
				// parameter, so this zeroed 8 of the struct's 96 bytes and left
				// every pointer field (fatm at offset 16 onward) as raw heap.
				// Third site of the same typo; see read_pdb.cpp:30, read_coor.cpp:258.
				memset(&(*residue)[FA->MIN_NUM_RESIDUE-1],0,sizeof(resid));
				//printf("memory reallocated for residue\n");
			}
      
			(*residue)[FA->res_cnt].fatm = (int*)malloc(FA->MIN_ROTAMER*sizeof(int));
			(*residue)[FA->res_cnt].latm = (int*)malloc(FA->MIN_ROTAMER*sizeof(int));
			(*residue)[FA->res_cnt].bond = (int*)malloc(FA->MIN_FLEX_BONDS*sizeof(int));
			if (!(*residue)[FA->res_cnt].fatm ||
			    !(*residue)[FA->res_cnt].latm ||
			    !(*residue)[FA->res_cnt].bond){
				fprintf(stderr,"ERROR: memory allocation error for residue.fatm || .latm || .bond.\n");
				free_altfdih();
				CloseFile_B(&infile_ptr, "r");
				Terminate(2);
			}
      
			memset((*residue)[FA->res_cnt].fatm,0,FA->MIN_ROTAMER*sizeof(int));
			memset((*residue)[FA->res_cnt].latm,0,FA->MIN_ROTAMER*sizeof(int));
			memset((*residue)[FA->res_cnt].bond,0,FA->MIN_FLEX_BONDS*sizeof(int));
      
			FA->num_het++;
			FA->het_res[FA->num_het]=FA->res_cnt;
			(*residue)[FA->res_cnt].bonded=NULL;
			(*residue)[FA->res_cnt].shortpath=NULL;
			(*residue)[FA->res_cnt].shortflex=NULL;
			FA->resligand = &(*residue)[FA->res_cnt];

			(*residue)[FA->res_cnt].type=1;
			strncpy((*residue)[FA->res_cnt].name,rnam,sizeof((*residue)[FA->res_cnt].name)-1);
			(*residue)[FA->res_cnt].name[sizeof((*residue)[FA->res_cnt].name)-1]='\0';

			(*residue)[FA->res_cnt].chn=buffer[11];
			if((*residue)[FA->res_cnt].chn == '-'){(*residue)[FA->res_cnt].chn=' ';}

			(*residue)[FA->res_cnt].rot=0;
			(*residue)[FA->res_cnt].fdih=0;
			for(i=0;i<=3;i++){bufnul[i]=buffer[i+13];}
			bufnul[4]='\0';
			int res_num = 0;
			if(sscanf(bufnul,"%d",&res_num) == 1){
				(*residue)[FA->res_cnt].number = res_num;
			}
		}
    
		//printf("residue[%d].rot = %d\n", res_cnt, (*residue)[res_cnt].rot);
    
		else if(strcmp(field,"HETTYP") == 0){
			if (FA->res_cnt <= 0) {
				fprintf(stderr, "ERROR: HETTYP record before RESIDU in %s.\n", ligfile);
				free_altfdih();
				CloseFile_B(&infile_ptr, "r");
				Terminate(2);
			}
			if (blen < 41) {
				fprintf(stderr, "WARNING: skipping short HETTYP line (length %zu < 41) in %s.\n",
				        blen, ligfile);
				continue;
			}
			if (FA->num_het_atm >= MAX_ATM_HET) {
				fprintf(stderr, "ERROR: ligand exceeds MAX_ATM_HET (%d) atoms in %s.\n",
				        MAX_ATM_HET, ligfile);
				free_altfdih();
				CloseFile_B(&infile_ptr, "r");
				Terminate(2);
			}

			for (i=0;i<5;i++){help[i]=buffer[6+i];}
			help[5]='\0';
			int serial = 0;
			if (sscanf(help, "%d", &serial) != 1 || serial < 0 || serial >= MAX_ATOM_NUMBER) {
				fprintf(stderr, "ERROR: invalid or out-of-range HETTYP atom serial '%s' in %s.\n",
				        help, ligfile);
				free_altfdih();
				CloseFile_B(&infile_ptr, "r");
				Terminate(2);
			}

			FA->atm_cnt++;
			FA->atm_cnt_real++;
      
			if(FA->atm_cnt==FA->MIN_NUM_ATOM){
	
				//printf("reallocating memory for atoms\n");
	
				FA->MIN_NUM_ATOM += 50;
	
				(*atoms) = (atom*)realloc((*atoms),FA->MIN_NUM_ATOM*sizeof(atom));
				if(!(*atoms)){
					fprintf(stderr,"ERROR: memory allocation error for atoms.\n");
					free_altfdih();
					CloseFile_B(&infile_ptr, "r");
					Terminate(2);
				}

				memset(&(*atoms)[FA->MIN_NUM_ATOM-50],0,50*sizeof(atom));

				//printf("memory reallocated for atoms\n");
			}
      

			//////////////////////////////////
			// num_atm assignment
			(*atoms)[FA->atm_cnt].number = serial;
			FA->num_atm[serial] = FA->atm_cnt;

			////////////////////////////////////

      
			(*atoms)[FA->atm_cnt].bond[0]=0;
			//printf("atm_cnt=%d\n",FA->atm_cnt);
			// set reside.fatm and residue.latm
			if(flag == 0){
				(*residue)[FA->res_cnt].fatm[0]=FA->atm_cnt;

				/*
				  printf("FA->het_res[%d]=%d\t(*residue)[FA->het_res[%d]].fatm[0]=%d\n",
				  FA->num_het,
				  FA->het_res[FA->num_het],
				  FA->num_het,
				  (*residue)[FA->het_res[FA->num_het]].fatm[0]);
				*/

				flag=1;
			}
			// Inclusive latm: atm_cnt was just incremented and is the index of
			// the atom currently being filled (same convention as Mol2/SDF
			// readers and read_pdb terminal residues). Using atm_cnt-1 dropped
			// the last HETTYP atom from fatm..latm → INI/pose emission N−1
			// (1P62 missing 90017, 1T40 missing 90027; pilot8 integrity gate).
			(*residue)[FA->res_cnt].latm[0] = FA->atm_cnt;
            
			// dummy atom type by default
			(*atoms)[FA->atm_cnt].type = FA->ntypes-1;
            
			help[0]=buffer[11];
			help[1]=buffer[12];
			help[2]='\0';
			
			int type = atoi(help);
			if(type && type >= 1 && type <= FA->ntypes)
				(*atoms)[FA->atm_cnt].type = type;
			else fprintf(stderr, "Invalid or unknown atom type for ligand atom number %d\n", (*atoms)[FA->atm_cnt].number);

			//printf("atom[%d].type=%d\n", (*atoms)[FA->atm_cnt].number, (*atoms)[FA->atm_cnt].type);
            
			for (i=0;i<4;i++){(*atoms)[FA->atm_cnt].name[i]=buffer[14+i];}
			(*atoms)[FA->atm_cnt].name[4]='\0';
      
			if((*atoms)[FA->atm_cnt].type > FA->ntypes){
				printf("WARNING: res %s atom %s has atom type %d when %d types are defined\n",
				       (*residue)[FA->res_cnt].name, (*atoms)[FA->atm_cnt].name, (*atoms)[FA->atm_cnt].type, FA->ntypes);
				printf("WARNING: type %d is set to dummy (39)\n", (*atoms)[FA->atm_cnt].type);
	      
				(*atoms)[FA->atm_cnt].type = 39;
			}

			(*atoms)[FA->atm_cnt].recs=buffer[19];
			(*atoms)[FA->atm_cnt].ncons=0;
			(*atoms)[FA->atm_cnt].cons=NULL;
			(*atoms)[FA->atm_cnt].graph=0;
			(*atoms)[FA->atm_cnt].coor_ref=NULL;
			(*atoms)[FA->atm_cnt].acs=-1.0f;
			
			for (j=0;j<3;j++){
				for (i=0;i<5;i++){
					help[i]=buffer[21+i+j*5];
				}
				help[5]='\0';
				int rec_val = 0;
				if(sscanf(help,"%d",&rec_val) != 1){
					rec_val = 0;
				}
				(*atoms)[FA->atm_cnt].rec[j] = rec_val;
			}
      
			for(i=0;i<5;i++){
				help[i]=buffer[36+i];
			}
			help[5]='\0';
			int graph_val = 0;
			if(sscanf(help,"%d",&graph_val) != 1){
				graph_val = 0;
			}
			(*atoms)[FA->atm_cnt].graph = graph_val;


			// set num_atm[] for the ligand
			FA->num_atm[serial]=FA->atm_cnt;
      
			// set atoms.radius
			//(*atoms)[FA->atm_cnt].radius=assign_radius((*atoms)[FA->atm_cnt].name);
      
			// set atoms.ofres
			(*atoms)[FA->atm_cnt].ofres=FA->res_cnt;
      
			/* printf("(%s) (%d) (%d) (%s) (%c) (%d) (%d) (%d) (%d)\n",
			   field,
			   (*atoms)[FA->atm_cnt].number,
			   (*atoms)[FA->atm_cnt].type,
			   (*atoms)[FA->atm_cnt].name,
			   (*atoms)[FA->atm_cnt].recs,
			   (*atoms)[FA->atm_cnt].rec[0],
			   (*atoms)[FA->atm_cnt].rec[1],
			   (*atoms)[FA->atm_cnt].rec[2],
			   (*atoms)[FA->atm_cnt].rec[3]
			   );
			*/
			FA->num_het_atm++;
		}
    
		// set residue.fdih and residue.bond
		else if(strcmp(field,"FLEDIH") == 0){ 
			if (FA->res_cnt <= 0) {
				fprintf(stderr, "ERROR: FLEDIH record before RESIDU in %s.\n", ligfile);
				free_altfdih();
				CloseFile_B(&infile_ptr, "r");
				Terminate(2);
			}
			if (blen < 9) {
				fprintf(stderr, "WARNING: skipping short FLEDIH line (length %zu < 9) in %s.\n",
				        blen, ligfile);
				continue;
			}
			(*residue)[FA->res_cnt].fdih++;
			//printf("fdih=%d\n",(*residue)[FA->res_cnt].fdih);

			if((*residue)[FA->res_cnt].fdih==FA->MIN_FLEX_BONDS){
				FA->MIN_FLEX_BONDS += 5;
	      
				// fdih
				//printf("re-allocating memory for fdih...\n");
				(*residue)[FA->res_cnt].bond = (int*)realloc((*residue)[FA->res_cnt].bond,FA->MIN_FLEX_BONDS*sizeof(int));
				if(!(*residue)[FA->res_cnt].bond){
					fprintf(stderr,"ERROR: memory allocation error for residue.bond.\n");
					free_altfdih();
					CloseFile_B(&infile_ptr, "r");
					Terminate(2);
				}
				//printf("memory re-allocated fdih...\n");
				memset(&(*residue)[FA->res_cnt].bond[FA->MIN_FLEX_BONDS-5],0,5*sizeof(int));

				// altfdih
				altfdih = (int**)realloc(altfdih,FA->MIN_FLEX_BONDS*sizeof(int*));
				if(!altfdih){
					fprintf(stderr,"ERROR: memory allocation failed for altfdih.\n");
					CloseFile_B(&infile_ptr, "r");
					Terminate(2);
				}
				
				for(i=FA->MIN_FLEX_BONDS-5;i<FA->MIN_FLEX_BONDS;i++){
					altfdih[i] = (int*)malloc(3*sizeof(int));
					if(!altfdih[i]){
						fprintf(stderr,"ERROR: memory allocation failed for altfdih[%d].\n",i);
						for (j = 0; j < i; ++j) free(altfdih[j]);
						free(altfdih);
						CloseFile_B(&infile_ptr, "r");
						Terminate(2);
					}
				}
			}
			
			for(k=0;k<3;k++) altfdih[(*residue)[FA->res_cnt].fdih][k]=0;
			
			for(i=7;i<9;i++) bufnul[i-7]=buffer[i];
			bufnul[2]='\0';
			if(sscanf(bufnul,"%d",&fdih) != 1){
				fdih = 0;
			}
      
			// Each entry is a 5-character serial starting at column 10.
			nfdih = (blen >= 15) ? static_cast<int>((blen - 10) / 5) : 0;
			if (nfdih > 3) {
				fprintf(stderr, "WARNING: FLEDIH record has %d entries; capping to 3.\n", nfdih);
				nfdih = 3;
			}
			//printf("nfdih=%d\n",nfdih);
			for(i=0;i<nfdih && i<3;i++){
				for(j=0;j<5;j++){
					bufnul[j]=buffer[i*5+j+10];
				}
				bufnul[5]='\0';
				if (sscanf(bufnul, "%d", &k) != 1 || k < 0 || k >= MAX_ATOM_NUMBER) {
					fprintf(stderr, "WARNING: invalid or out-of-range FLEDIH serial '%s'; skipping.\n",
					        bufnul);
					continue;
				}
				const int atm_idx = FA->num_atm[k];
				if (atm_idx <= 0 || atm_idx > FA->atm_cnt) {
					fprintf(stderr, "WARNING: FLEDIH serial %d maps to out-of-range index %d; skipping.\n",
					        k, atm_idx);
					continue;
				}
				
				altfdih[(*residue)[FA->res_cnt].fdih][i] = atm_idx;
				
				if ((*residue)[FA->res_cnt].bond[(*residue)[FA->res_cnt].fdih]==0){
					(*residue)[FA->res_cnt].bond[(*residue)[FA->res_cnt].fdih] = atm_idx;
				}
			        //printf("added %d to bond=%d\n",(*residue)[FA->res_cnt].bond[(*residue)[FA->res_cnt].fdih],(*residue)[FA->res_cnt].fdih);
			}
      
			//old code
			//sscanf(buffer,"%s %d %d",field,&i,&l);
			//(*residue)[FA->res_cnt].bond[(*residue)[FA->res_cnt].fdih]=FA->num_atm[l];
		        //printf("res_cnt: %d\tbond #(fdih): %d\tnum_atm: %d\n", FA->res_cnt, (*residue)[FA->res_cnt].fdih, FA->num_atm[l]);
		}
    
		// set residue.gpa
		else if(strcmp(field,"GPATOM") == 0){
			if (FA->res_cnt <= 0) {
				fprintf(stderr, "ERROR: GPATOM record before RESIDU in %s.\n", ligfile);
				free_altfdih();
				CloseFile_B(&infile_ptr, "r");
				Terminate(2);
			}
			if (sscanf(buffer, "%6s %d %d %d", field, &i, &j, &l) != 4 ||
			    i < 0 || i >= MAX_ATOM_NUMBER ||
			    j < 0 || j >= MAX_ATOM_NUMBER ||
			    l < 0 || l >= MAX_ATOM_NUMBER) {
				fprintf(stderr, "ERROR: invalid or out-of-range GPATOM serials in %s.\n", ligfile);
				free_altfdih();
				CloseFile_B(&infile_ptr, "r");
				Terminate(2);
			}
			const int gi = FA->num_atm[i];
			const int gj = FA->num_atm[j];
			const int gl = FA->num_atm[l];
			if (gi <= 0 || gi > FA->atm_cnt ||
			    gj <= 0 || gj > FA->atm_cnt ||
			    gl <= 0 || gl > FA->atm_cnt) {
				fprintf(stderr, "ERROR: GPATOM serials (%d, %d, %d) map to invalid atom indices in %s.\n",
				        i, j, l, ligfile);
				free_altfdih();
				CloseFile_B(&infile_ptr, "r");
				Terminate(2);
			}
			// only allocate memory for gpa for ligand
			free((*residue)[FA->res_cnt].gpa);
			(*residue)[FA->res_cnt].gpa = (int*)malloc(3*sizeof(int));
			if(!(*residue)[FA->res_cnt].gpa){
				fprintf(stderr,"ERROR: memory allocation error for residue.gpa.\n");
				free_altfdih();
				CloseFile_B(&infile_ptr, "r");
				Terminate(2);
			}
      
			(*residue)[FA->res_cnt].gpa[0] = gi;
			(*residue)[FA->res_cnt].gpa[1] = gj;
			(*residue)[FA->res_cnt].gpa[2] = gl;
			//printf("res_cnt[%d]=gpa0: %d gpa1: %d gpa2: %d\n",FA->res_cnt,(*residue)[FA->res_cnt].gpa[0],(*residue)[FA->res_cnt].gpa[1],(*residue)[FA->res_cnt].gpa[2]);
		}

    
		// set atoms.bond
		else if(strcmp(field,"CONECT") == 0){
			read_conect(FA,atoms,buffer);
		}
    
		/*
		// reads IC data file name
		if(strcmp(field,"ICDATA") == 0){
		sscanf(buffer,"%s %s",field,icfile);
		//printf("BUFFER=<%s>\n",buffer);
		//printf("ICFILE=<%s>\n",icfile);
		//PAUSE;
		}
		*/

		else if(strcmp(field,"ENDINP") == 0){ 
			CloseFile_B(&infile_ptr,"r");
			infile_ptr = NULL;
			break;
		}
	}
	if (infile_ptr != NULL) {
		CloseFile_B(&infile_ptr, "r");
		infile_ptr = NULL;
	}

	if (FA->res_cnt <= 0 || FA->num_het <= 0) {
		fprintf(stderr, "ERROR: no RESIDU record found in ligand file: %s\n", ligfile);
		free_altfdih();
		Terminate(2);
	}
  
	// corrects the value of rec[] to internal number scheme
	for(i=(*residue)[FA->res_cnt].fatm[0];i<=(*residue)[FA->res_cnt].latm[0];i++){
		if((*atoms)[i].recs == 'm'){
      
			for(l=0;l<=3;l++){
				const int rec_serial = (*atoms)[i].rec[l];
				if(rec_serial != 0){
					if (rec_serial < 0 || rec_serial >= MAX_ATOM_NUMBER) {
						fprintf(stderr, "ERROR: out-of-range rec[%d] serial %d for atom %d.\n",
						        l, rec_serial, (*atoms)[i].number);
						free_altfdih();
						Terminate(2);
					}
					const int mapped = FA->num_atm[rec_serial];
					if (mapped <= 0 || mapped > FA->atm_cnt) {
						fprintf(stderr, "ERROR: rec[%d] serial %d maps to invalid atom index %d.\n",
						        l, rec_serial, mapped);
						free_altfdih();
						Terminate(2);
					}
					(*atoms)[i].rec[l] = mapped;
				}
	
				//printf("atoms[%d].rec[%d]=%d ",FA->atm_cnt,l,(*atoms)[FA->atm_cnt].rec[l]);
			}
			//PAUSE;
		}
	}
  
	infile_ptr=NULL;
	// reads icfile to set atoms.dis atoms.ang and atoms.dih
	if (!OpenFile_B(icfile,"r",&infile_ptr)) {
		free_altfdih();
		Terminate(8);
	}
  
	while (fgets(buffer, sizeof(buffer),infile_ptr)){
		std::size_t blen = std::strlen(buffer);
		while (blen > 0 && (buffer[blen - 1] == '\n' || buffer[blen - 1] == '\r')) {
			buffer[--blen] = '\0';
		}
		if (blen <= 7) {
			continue;
		}

		for (i=0;i<6;i++){field[i]=buffer[i];}
		field[6]='\0';
	  
		// set residue.reference pcg
		if(strcmp(field,"REFPCG") == 0){      
			const std::size_t copy_len = std::min<std::size_t>(26, blen - 7);
			std::memcpy(bufnul, &buffer[7], copy_len);
			bufnul[copy_len] = '\0';
			if (sscanf(bufnul, "%f %f %f", &FA->ori[0], &FA->ori[1], &FA->ori[2]) != 3) {
				fprintf(stderr, "WARNING: malformed REFPCG line in %s.\n", icfile);
			}

		}else{

			for(i=0;i<=4;i++){bufnul[i]=buffer[i];}
			bufnul[5]='\0';
			int serial = 0;
			if (sscanf(bufnul, "%d", &serial) != 1 || serial < 0 || serial >= MAX_ATOM_NUMBER) {
				fprintf(stderr, "WARNING: invalid or out-of-range IC serial '%s' in %s; skipping.\n",
				        bufnul, icfile);
				continue;
			}
			l = FA->num_atm[serial];
			if (l <= 0 || l > FA->atm_cnt) {
				fprintf(stderr, "WARNING: IC serial %d maps to out-of-range index %d in %s; skipping.\n",
				        serial, l, icfile);
				continue;
			}
			//printf("l=<%d>\n",l);
			const std::size_t copy_len = std::min<std::size_t>(26, blen - 7);
			std::memcpy(bufnul, &buffer[7], copy_len);
			bufnul[copy_len] = '\0';
			if (sscanf(bufnul, "%f %f %f",
			           &(*atoms)[l].dis, &(*atoms)[l].ang, &(*atoms)[l].dih) != 3) {
				fprintf(stderr, "WARNING: malformed IC record for atom serial %d in %s; skipping.\n",
				        serial, icfile);
				continue;
			}
		  
			(*atoms)[l].dis += 0.0001f;
			(*atoms)[l].ang += 0.0001f;
			(*atoms)[l].dih += 0.0001f;
			//printf("%8.3f %8.3f %8.3f\n",(*atoms)[l].dis,(*atoms)[l].ang,(*atoms)[l].dih);
		}
	}
	CloseFile_B(&infile_ptr,"r");
	//PAUSE;

	printf("the protein center of coordinates is: %8.3f %8.3f %8.3f\n", FA->ori[0],FA->ori[1],FA->ori[2]);
	
	// creates list of atoms in ligand to create cc
	buildlist(FA,*atoms,*residue,FA->res_cnt,0,&natm,list);
	if (natm < 0 || natm > MAX_ATM_HET) {
		fprintf(stderr, "ERROR: buildlist returned out-of-range natm=%d (max %d).\n",
		        natm, MAX_ATM_HET);
		free_altfdih();
		Terminate(2);
	}
	//  for(i=1;i<=residue[res_cnt].fdih;i++)
	//printf("%2d=%6d%6d%6d\n",i,altfdih[i][0],altfdih[i][1],altfdih[i][2]);
	
	if((*residue)[FA->res_cnt].fdih > 0){
		assign_shift(*atoms,*residue,FA->res_cnt,natm,list,altfdih);
	}

	FA->optres[0].rnum=FA->res_cnt;
	FA->optres[0].type=1;
	FA->optres[0].tot=FA->num_het_atm;

	//*****NEW*****
	//neighbours n-bonds-away are stored in memory
	for(i=0;i<natm;i++){
		nbonded=0;
		if (list[i] <= 0 || list[i] > FA->atm_cnt) {
			fprintf(stderr, "ERROR: buildlist entry %d out of range (%d).\n", i, list[i]);
			free_altfdih();
			Terminate(2);
		}
		bondedlist(*atoms,list[i],FA->bloops,&nbonded,bondlist,neighbours);
		if (nbonded < 0 || nbonded > MAX_ATM_HET) {
			fprintf(stderr, "ERROR: bondedlist returned out-of-range nbonded=%d (max %d).\n",
			        nbonded, MAX_ATM_HET);
			free_altfdih();
			Terminate(2);
		}
		update_bonded(&(*residue)[FA->res_cnt],natm,nbonded,bondlist,neighbours);
		
		/*
		  printf("bondlist[%d] for atom %d\t",i,(*atoms)[list[i]].number);
		  for(j=0;j<nbonded;j++) printf("%6d",(*atoms)[bondlist[j]].number);
		  printf("\n");
		*/
	}

	// prints bonded matrix
	/*
	  for(i=0;i<natm;i++){
	  printf("\t%5d\t",(*atoms)[(*residue)[FA->res_cnt].fatm[0]+i].number);
	  for(j=0;j<natm;j++){
	  printf("%3d",(*residue)[FA->res_cnt].bonded[i][j]);
	  }
	  printf("\n");
	  }
	  getchar();
	*/
	
	shortest_path(&(*residue)[FA->res_cnt],natm,*atoms);
	assign_shortflex(&(*residue)[FA->res_cnt],natm,(*residue)[FA->res_cnt].fdih,*atoms);
	
	FA->num_optres++;
	
	buildcc(FA,*atoms,natm,list);
	
	for(i=(*residue)[FA->res_cnt].fatm[0];i<=(*residue)[FA->res_cnt].latm[0];i++){
		//printf("%d %8.3f %8.3f %8.3f\n",(*atoms)[i].number,(*atoms)[i].coor[0],(*atoms)[i].coor[1],(*atoms)[i].coor[2]);
		for(j=0; j<3; j++){
			(*atoms)[i].coor_ori[j] = (*atoms)[i].coor[j];
		}
	}

	free_altfdih();

	return;
}
