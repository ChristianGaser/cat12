function dcm2bids = cat_conf_dcm2bids(expert)
%cat_conf_dcm2bids. Batch definition to convert DICOM to BIDS. 

  if ~exist('expert','var')
    expert = cat_get_defaults('extopts.expertgui'); 
  end
  def = cat_io_dcm2bids_defaults; % default values (see cat_io_dcm2bids_defaults)

  % define input
  datadir          = cfg_files;
  datadir.tag      = 'data';
  datadir.name     = 'Input Directories';
  datadir.filter   = 'dir';
  datadir.ufilter  = '.*';
  datadir.num      = [1 Inf];
  datadir.help     = {
   ['Select directories with DICOM data. The directories and all their sub-directories are imported ' ...
    'into the database of the output directory (outputdir/studyDBdir/catDCM2BIDSdb) and then exported ' ...
    'to BIDS. ']
    ''
   ['To export already imported data again (e.g. with other protocols or if the DICOM data is no ' ...
    'longer available), select directories of this database: ']
    '  catDCM2BIDSdb .. all scans of the database'
    '  catDCM2BIDSdb/sub-*[/ses-*[/snr-*]] .. all scans of a subject, session, or a single scan'
    ''
    };

  % parallel processes (as nproc of the CAT segmentation, but at most 4, 
  % as the DTI and rs-fMRI preprocessing need more memory)
  try
    numcores = min(4,max(cat_get_defaults('extopts.nproc'),1)); 
    if ispc, numcores = max(1,round(numcores/2)); end
  catch
    numcores = 0; 
  end
  if numcores == 1 || isdeployed, numcores = 0; end
  nproc            = cfg_entry;
  nproc.tag        = 'nproc';
  nproc.name       = 'Split job into separate processes';
  nproc.strtype    = 'w';
  nproc.num        = [1 1];
  nproc.val        = {numcores};
  nproc.hidden     = numcores <= 1 || isdeployed;
  nproc.help       = {
   ['The scans are processed in subject packages (all scans of a subject), which can be processed by ' ...
    'separate MATLAB processes in the background (0 - this process). Each process takes the next package ' ...
    'until all packages are processed, whereas this process shows the output of each finished package and ' ...
    'writes the outputs of all subjects (tables, report, rendering) at the end. ']
    ''
   ['Keep in mind that each process needs about 4 GB RAM (segmentation, DTI, and rs-fMRI), which should ' ...
    'be considered to choose the appropriate number of processes. The Parallel Computing Toolbox is not ' ...
    'required. ']
    };

  % output directory
  outdir            = cfg_files;
  outdir.tag        = 'outdir';
  outdir.name       = 'Output Directory';
  outdir.filter     = 'dir';
  outdir.ufilter    = '.*';
  outdir.num        = [1 1];
  % box-drawing characters for the directory tree (├─ entry, └─ last entry, │ continuation)
  b = [char(9500) char(9472) ' ']; e = [char(9492) char(9472) ' ']; v = [char(9474) '  ']; s = '   ';
  outdir.help       = {[ ...
    'Select a directory where files are written to. ' ...
    'The batch will create a subdirectory "catDCM2BIDS" with converted NIFTI/JSON data. ' ...
    'In case of protocolsubdirs, the batch will create a protocol-conform and a non-conform BIDS structure.' ...
    'It will also create a subdirectory with used MR protocols and final reports. ']
    ''
    'outputdir/studyDBdir/'
   ['  ' b 'BIDS']
   ['  ' v e 'BIDS[-protocoldirs]']
   ['  ' v s e '[BIDS-protocoldir]']
   ['  ' v s s b '[derivatives']
   ['  ' v s s v e 'catDCM2BIDS]']
   ['  ' v s s v s e 'sub-[siteID-]patientID']
   ['  ' v s s v s s e 'ses-[date|seriesID]']
   ['  ' v s s v s s s e '{anat|dwi|func|fmaps|...}']
   ['  ' v s s v s s s s e '*sub-*_ses-*_*.{nii|json} .. processed data']
   ['  ' v s s e 'sub-[siteID-]patientID']
   ['  ' v s s s e 'ses-[date|seriesID]']
   ['  ' v s s s s e '{anat|dwi|func|fmaps|...}']
   ['  ' v s s s s s e 'sub-*_ses-*_*.{nii|json} .. raw images']
   ['  ' b 'BIDS-private          .. critical patient information (name, day of birth)']
   ['  ' b 'BIDS-report           .. report figure (report_*.pdf), tables, and renderings']
   ['  ' b 'catDCM2BIDSdb         .. main "database"']
   ['  ' e 'catDCM2BIDSdb-tables  .. main database overview tables']
   ''
    };
  clear b e v s;
  
  subdir            = cfg_entry;
  subdir.tag        = 'subdir';
  subdir.name       = 'Database Directory';
  subdir.strtype    = 's';
  subdir.num        = [1 Inf];
  subdir.val        = {def.subdir};
  subdir.help       = {
   ['The directory is created within the chosen output directory. ' ...
    'To use it also in BIDS use only letters and digits. ']
    ''
    };




  % Study setup (see dataset below)
  % =======================================================================
  % directories with the protocol definitions (see cat_io_dcm2bids_protocols)
  protocoldir          = cfg_files;
  protocoldir.tag      = 'Pprotocoldirs';
  protocoldir.name     = 'Protocol Directories';
  protocoldir.filter   = 'dir';
  protocoldir.ufilter  = '.*';
  protocoldir.val      = {{''}};
  protocoldir.num      = [0 Inf];
  protocoldir.help     = {
   ['Directories with the MRI protocols of the study, i.e. one JSON file per protocol with its DICOM parameters ' ...
    '(e.g. SeriesDescription, EchoTime, RepetitionTime) and an optional qc*.json file with the ranges of its ' ...
    'quality measures. The scans are tested against these protocols and named by the file name of the fitting ' ...
    'protocol (acq-<series number><file name>). Without directory, all scans are exported. ']
    ''
   ['Examples: DCM2BIDS/protocols/ADNI4, DZPG3T, NKI-RS, and NKI-TRT. See DCM2BIDS/readme.txt and the CAT manual ' ...
    'for the setup of own protocols. ']
    };

  % select files with center information 
  % automatic naming based on the site name and scanner field strength.
  centerdict          = cfg_files;
  centerdict.tag      = 'Pcenterdict';
  centerdict.name     = 'Center Dictionary File (expert)';
  centerdict.filter   = 'any';
  centerdict.ufilter  = 'site.*\.json$';
  centerdict.val      = {{''}};
  centerdict.num      = [0 Inf];
  centerdict.hidden   = true;
  centerdict.help     = {
    ['JSON file with the sites of the scanners (DeviceSerialNumber): site abbreviation of the BIDS labels, ' ...
     'optional siteID of the anonymized BIDS, and optional color in the report figure. ' ...
     'Template and details: DCM2BIDS/studies/template/sites.json and DCM2BIDS/readme.txt. ']
    ''
    };
    


  % Options:
  % =======================================================================

  % subjectID definition
  subIDform         = cfg_menu;
  subIDform.tag     = 'subIDform';
  subIDform.name    = 'Subject ID form (expert)';
  subIDform.help    = {
    ['Definition of the BIDS subject ID with PatientID (PID) only or as combination ' ...
    'with the SITE, as DeviceSerialNumber or recoded by a fitting entry in the ' ...
    '"Center Dictionary File". The SITE entry is used by default as the PID is given ' ...
    'by a center and might be not unique in multicenter studies. ']
    };
  subIDform.labels  = {
    'sub-PID', ...
    'sub-SITE-PID', ...
    };
  subIDform.values  = {1,2};
  subIDform.val     = {def.opts.subIDform};
  subIDform.hidden  = expert<1;



  % zipping
  gzipi            = cfg_menu;
  gzipi.tag        = 'gzipi';
  gzipi.name       = 'GZIP Internal Images (expert)';
  gzipi.labels     = {'Yes','No'};
  gzipi.values     = {1,0};
  gzipi.val        = {def.opts.gzipi};
  gzipi.hidden     = expert<1;
  gzipi.help       = {'GZIP the NIFTI images of the internal database (catDCM2BIDSdb) to save space.'};

  gzipe            = cfg_menu;
  gzipe.tag        = 'gzipe';
  gzipe.name       = 'GZIP Output Images';
  gzipe.labels     = {'Yes','No'};
  gzipe.values     = {1,0};
  gzipe.val        = {def.opts.gzipe};
  gzipe.help       = {'GZIP output NIFTI files in the BIDS directories. This might help in case of further SPM preprocesing.'};

  % limit output
  output           = cfg_menu;
  output.tag       = 'output';
  output.name      = 'BIDS output';
  if expert
    output.labels    = { ...
      'Overview Protocols/Studies (0)', ...
      'Overview + BIDS but only JSON (1)', ...
      'Overview + BIDS of Fitting Protocols/Studies (2)', ...
      'Overview + BIDS of Fitting Protocols/Studies with preprocessing results (3)', ...
      'Overview + BIDS of All Protocols/Studies (4)', ...
      'Overview + BIDS of All Protocols/Studies with preprocessing results (5)'};
    output.values    = {0,1,2,3,4,5};
    output.val       = {def.opts.output};
    output.help      = {
      ['Use option 0 to import a subset of the data without running further processing and BIDS output ' ...
      'to get an overview of the used protocols and prepare your own protocol filter sets. '] 
      'Option 1 exports the sidecars (JSON) of all scans to BIDS, i.e. without images. ' 
      ['Options 2 and 3 export the scans with a conform or semiconform protocol (protocol fit rating PFR of at most 4.5) ' ...
      'and the scans of a broad fallback protocol (T1w, T2w, FLAIR, BOLD, and DWI, see DCM2BIDS/protocols/nonconform) ' ...
      'with "nonconform" in the acq label. Options 4 and 5 export all scans (BIDS directory with "-nonconform"). ']
      ['Options 3 and 5 also export the maps of the basic preprocessing (label map, bias-corrected image, ' ...
      'normalized GM, DTI maps, rs-fMRI mean and matrix) to the BIDS derivatives. Otherwise, these maps stay in the ' ...
      'internal database and are only used for the renderings and the report. ']
      ''
      };
  else
    output.labels    = { ...
      'Only JSON', ...
      'Only Fitting Protocols/Studies', ...
      'All Protocols/Studies'};
    output.values    = {1,2,4};
    outputmap        = [1 1 2 2 4 4]; % (expert options without the export of the preprocessing results)
    output.val       = {outputmap(min(5,max(0,def.opts.output)) + 1)};
    output.help      = {
      ['Use JSON to fast import data without converting and processing of the image ' ...
       'to get an overview of the used protocols and prepare protocol filter sets. ' ...
       'Otherwise you can import and processes scans only fitting or all scans, where a ' ...
       'fitting referes to conform or semiconform protocol, i,e., scans with FPR (protocol fit rating) of ' ...
       'at most 4.5). ']};
  end
  

  % anonymized DICOM export (see cat_io_dcm2bids_export)
  dicomexport        = cfg_menu;
  dicomexport.tag    = 'dicomexport';
  dicomexport.name   = 'DICOM export';
  dicomexport.labels = {'No','Scans fitting the protocols','All imported scans'};
  dicomexport.values = {0,1,2};
  dicomexport.val    = {def.opts.dicomexport};
  dicomexport.help   = {
    'Pseudo-anonymised DICOM output:'
    ''
   ['Export of the DICOM files of the imported scans with cleaned headers and defaced images into the directory ' ...
    'catDCM2BIDSdb-dicom, e.g. to transfer the data to a central site that runs this batch again. ' ...
    'Option 1 exports the scans with conform or semiconform protocol (all scans without protocols), option 2 all ' ...
    'imported scans (localizers, scouts, derived and 2D images are not imported). ']
    ''
   ['Each run with new scans writes a directory <date-time> with one zip file per session (DICOM files in the ' ...
    'layout of the internal database) and a table of its content. Each scan is exported only once, i.e. the run ' ...
    'directories can be removed after the upload. The tables scans and sessions give an overview of all exports ' ...
    '(without personal data). ']
    ''
   ['Header: the names of the patient (replaced by the PatientID), physicians, and operators, addresses, phone ' ...
    'numbers, other IDs, and comments are cleaned, and the birth date is set to the 15th of the month (anonymization), ' ...
    'whereas the fields used by the batch are kept (e.g. PatientID, sex, age, dates, UIDs, scanner, protocol, and ' ...
    'private fields). A warning is given if parts of the patient name are found in other fields. The PatientID is ' ...
    'not changed and has to be a pseudonym! ']
    'Images: defaced as the BIDS export (anatomical scans, all scans for the extensive anonymization). '
   ['Limitations: only DICOM files with explicit VR little endian are exported, and UIH mosaic images (e.g. DTI ' ...
    'saved by slice) cannot be defaced yet, i.e. they are not exported if they have to be defaced. ']
    ''
    'THE EXPORT IS NOT AN ARCHIVE OR BACKUP OF THE ORIGINAL DATA, AS THE HEADERS ARE CLEANED AND THE IMAGES ARE DEFACED. KEEP THE ORIGINAL DATA! '
    ''
    };

  exportmode        = cfg_menu;
  exportmode.tag    = 'exportmode';
  exportmode.name   = 'Export mode';
  exportmode.labels = {'Extend','Only selected'};
  exportmode.values = {1,2};
  exportmode.val    = {def.opts.exportmode};
  exportmode.help   = {
   ['Extend adds the scans of this run to the BIDS directory and the DICOM export, i.e. they contain the scans of ' ...
    'all runs (e.g. for a growing study). ']
    ''
   ['Only selected writes the scans of this run (input selection, also of previously imported data, e.g. directories ' ...
    'of the database) into separate directories <BIDS>-selected and catDCM2BIDSdb-dicom-selected (with their own ' ...
    'reports), which are removed and written again by each run of this mode, e.g. to share a subset. The directories ' ...
    'of the mode extend are not changed, and the internal database is always extended. ']
    ''
    };

  agelimit          = cfg_entry;
  agelimit.tag      = 'agelimit';
  agelimit.name     = 'Age limit';
  agelimit.strtype  = 'r';
  agelimit.num      = [1 2];
  agelimit.val      = {def.opts.agelimit};
  agelimit.hidden   = expert < 1;
  agelimit.help     = {
   ['Age range [min max] of the sessions in years. Sessions outside the range or without age are not processed ' ...
    '(listed as warning and in the table catDCM2BIDSdb-tables/excluded_sessions), e.g. the age 0 of many DICOMs is ' ...
    'an undefined age, and the preprocessing of infants below one year is not robust enough for most studies. ' ...
    '[-Inf Inf] keeps all sessions (also sessions without age). ']
    ''
    };

  % anonymize .. always required !
  anonymize         = cfg_menu;
  anonymize.tag     = 'anonymize';
  if expert
    anonymize.name    = 'Anonymization level (expert)';
    anonymize.labels  = {'No','Pseudonymized','Anonymized'}; 
    anonymize.values  = {0,1,2};
    anonymize.help    = {
      'Anonymization of the BIDS export (directory BIDS-<level>) and the DICOM export: '
      ''
     ['No (0): personal data (subject labels with the PatientID, session labels with date and time, acquisition time ' ...
      'of the sessions in the sessions files, images with faces), i.e. not for sharing (BIDS directory without level ' ...
      'name). ']
     ['Pseudonymized (1): subject labels with the site and the PatientID (that has to be a pseudonym), session labels ' ...
      'with the scan date, acquisition time of the sessions with the full hour (acq_time of the sessions files, rounded ' ...
      'down), age with one decimal, defaced anatomical images, no acquisition times in the NIfTI headers. ' ...
      'The DICOM export keeps the PatientID, dates, and UIDs, but cleans names, addresses, IDs, and comments (birth date ' ...
      'at the 15th of the month). ']
     ['Anonymized (2): subject labels with the site and a number (e.g. sub-07SI30T00001), where the site label contains ' ...
      'no location, only the siteID of the site dictionary (empty by default) and the manufacturer and field strength ' ...
      '(e.g. SI30T without siteID), no scanner model and coils and only the type of the software version (e.g. XA) in ' ...
      'the sidecars and report protocols, session labels with the time ' ...
      'since the first session of the subject (e.g. ses-w0000 and ses-w0052 one year later, unit in weeks by default, ' ...
      'see opts.sesunit in cat_io_dcm2bids_defaults), the acquisition time of each session in the sessions files ' ...
      '(acq_time: date of the session label and the center of the 3-hour interval of the time of the day, e.g. ' ...
      '1900-12-31T10:30:00), age in years, defaced images of all scans. The DICOM export uses ' ...
      'the subject and session labels as PatientID, PatientName, and StudyID, shifts the dates of a session to the ' ...
      'date of its label (first session at 1900-01-01) and its times so that it starts at the center of its 3-hour ' ...
      'interval of the day (i.e. the timing of scans and slices is kept), shifts the birth date by the offset of the ' ...
      'subject (on the 15th of the month), replaces the UIDs (also in private fields) and the scanner ' ...
      'and institution by the site label, removes the address, station, model, coils, department, and study and ' ...
      'procedure descriptions (the software version is kept for the conversion), and replaces parts of the patient ' ...
      'name, the PatientID, the serial number, and the institution, city, model, and coil names in other fields by ' ...
      'X. The key (numbers and date ' ...
      'offsets) stays in the database (catDCM2BIDSdb/catDCM2BIDSanonymization.json) and the private tables, i.e. the ' ...
      'creator can still identify the subjects (e.g. in case of findings). The import of an anonymized DICOM export ' ...
      'gives the labels of the anonymized BIDS export (dates from 1850 to 1949 are treated as anonymized). ']
      ''
     ['Limitations: the anonymization is a best effort of the software without any warranty. Defaced (and also ' ...
      'skull-stripped) images, rare phenotypes, small sites, the phenotypic data of the user tables, and other ' ...
      'information can allow a re-identification. THE USER IS RESPONSIBLE FOR CHECKING THE DATA AND FOR THE DATA ' ...
      'PROTECTION RULES OF THE STUDY BEFORE SHARING. ']
      ''
      };
  else
    anonymize.name    = 'Anonymization level';
    anonymize.labels  = {'Pseudonymized','Anonymized'};
    anonymize.values  = {1,2};
    anonymize.help    = {
      'Anonymization of the BIDS export (directory BIDS-<level>) and the DICOM export: '
      ''
     ['Pseudonymized: subject labels with the site and the PatientID (that has to be a pseudonym), session labels ' ...
      'with the scan date, acquisition time of the sessions with the full hour (acq_time of the sessions files, rounded ' ...
      'down), age with one decimal, defaced anatomical images, no acquisition times in the NIfTI headers. ' ...
      'The DICOM export keeps the PatientID, dates, and UIDs, but cleans names, addresses, IDs, and comments (birth date ' ...
      'at the 15th of the month). ']
      ''
     ['Anonymized: subject labels with the site and a number (e.g. sub-07SI30T00001), where the site label contains ' ...
      'no location, only the siteID of the site dictionary (empty by default) and the manufacturer and field strength ' ...
      '(e.g. SI30T without siteID), no scanner model and coils and only the type of the software version (e.g. XA) in ' ...
      'the sidecars and report protocols, session labels with the time ' ...
      'since the first session of the subject (e.g. ses-w0000 and ses-w0052 one year later, unit in weeks by default, ' ...
      'see opts.sesunit in cat_io_dcm2bids_defaults), the acquisition time of each session in the sessions files ' ...
      '(acq_time: date of the session label and the center of the 3-hour interval of the time of the day, e.g. ' ...
      '1900-12-31T10:30:00), age in years, defaced images of all scans. The DICOM export uses ' ...
      'the subject and session labels as PatientID, PatientName, and StudyID, shifts the dates of a session to the ' ...
      'date of its label (first session at 1900-01-01) and its times so that it starts at the center of its 3-hour ' ...
      'interval of the day (i.e. the timing of scans and slices is kept), shifts the birth date by the offset of the ' ...
      'subject (on the 15th of the month), replaces the UIDs (also in private fields) and the scanner ' ...
      'and institution by the site label, removes the address, station, model, coils, department, and study and ' ...
      'procedure descriptions (the software version is kept for the conversion), and replaces parts of the patient ' ...
      'name, the PatientID, the serial number, and the institution, city, model, and coil names in other fields by ' ...
      'X. The key (numbers and date ' ...
      'offsets) stays in the database (catDCM2BIDSdb/catDCM2BIDSanonymization.json) and the private tables, i.e. the ' ...
      'creator can still identify the subjects (e.g. in case of findings). The import of an anonymized DICOM export ' ...
      'gives the labels of the anonymized BIDS export (dates from 1850 to 1949 are treated as anonymized). ']
      ''
     ['Limitations: the anonymization is a best effort of the software without any warranty. Defaced (and also ' ...
      'skull-stripped) images, rare phenotypes, small sites, the phenotypic data of the user tables, and other ' ...
      'information can allow a re-identification. THE USER IS RESPONSIBLE FOR CHECKING THE DATA AND FOR THE DATA ' ...
      'PROTECTION RULES OF THE STUDY BEFORE SHARING. ']
      ''
      };
  end
  anonymize.val     = {def.opts.anonymize};
  
 
  % preprocessing
  preprocessing         = cfg_menu;
  preprocessing.tag     = 'preprocessing';
  preprocessing.name    = 'Run basic preprocessing';
  preprocessing.labels  = {'No','Yes (best scan)','Yes (all scans)'}; 
  preprocessing.values  = {0,1,2};
  preprocessing.val     = {def.opts.preprocessing};
  preprocessing.help    = { ...
   ['Run SPM preprocessing to estimate brain tissue volumes (anat), ' ...
    'diffusivity (FA/AD) and functional connectivity using SPM. '] 
    ''
   ['"Best scan" segments one anatomical scan per session (T1w, otherwise UNIT1, T2w, or FLAIR; of several scans ' ...
    'the one with the best quality rating) and, for fast preprocessing levels, only the first DWI and BOLD scan of ' ...
    'a protocol. "All scans" processes all anatomical, DWI, and rs-fMRI scans, e.g. for rescans and test-retest ' ...
    'data, whereas the best anatomical scan remains the reference of the session. ']
    ''
   ['The maps stay in the internal database and are used for the renderings and the report ' ...
    '(see the BIDS output for their export). ']
    ''
    };
  

  % preprocessing level, i.e. the accuracy and processing time of the DTI 
  % and rs-fMRI measures (see levelParameters in cat_io_dcm2bids_pp_anat): the 
  % default user selects the optimized level or the preview, whereas the 
  % expert enters a (continuous) level with the evaluation table as help
  if expert > 1
    pplevel             = cfg_entry;
    pplevel.tag         = 'pplevel';
    pplevel.name        = 'Preprocessing accuracy level (expert)';
    pplevel.strtype     = 'r';
    pplevel.num         = [1 1];
    pplevel.val         = {def.opts.pplevel};
    pplevel.help        = { ...
      ['Accuracy and processing time of the DTI and rs-fMRI measures as continuous level from 1 to 4 (the ' ...
       'segmentation of the anatomical scans is the same for all levels, see levelParameters in cat_io_dcm2bids_pp_anat), ' ...
       'and level 0 for the high reliability of the rs-fMRI measures: ']
      ['  0 - high reliability: level 1 with the rs-fMRI denoising for the test-retest reliability (without low-pass ' ...
       'filter, with the 6 low-pass filtered motion parameters, and the censoring of volumes with motion), i.e. other ' ...
       'rs-fMRI measures than the levels 1 to 4']
      '  1 - full quality: SPM default parameters of the distortion correction (SCOPE) at the native resolution (reference)'
      '  2 - optimized: fast settings of SCOPE at 2.5 mm'
      '  3 - quick review: SCOPE at 4 mm, the first DWI scan of each protocol (b-values), and the first rs-fMRI scan per session (one segmentation per session for all levels)'
      '  4 - preview: SCOPE at 6 mm (rough maps)'
      ''
      ['Evaluation with a pilot session (T1w, 2 DWI, and rs-fMRI scans): processing time, differences to level 1 ' ...
       '(WM FA, tSNR, and segregation), and correlation with level 1 (FA map and connectivity matrix): ']
      '  level           time    WM FA   r(FA map)  tSNR   segregation  r(conn)'
      '  1 full quality  26 min  0.372     1        37.8     0.731        1'
      '  1.5             17 min  +0.000    0.98     -0.1    +0.007        0.999'
      '  2 optimized      9 min  +0.001    0.98     +0.0    +0.019        0.999'
      '  2.5              7 min  +0.001    0.96     -0.1    +0.014        0.998'
      '  3 quick review   4 min  +0.001    0.95     +0.1    +0.018        0.997'
      '  3.5            2.5 min  +0.001    0.95     -0.2    +0.007        0.996'
      '  4 preview      2.5 min  +0.001    0.93     +0.2    +0.008        0.996'
      ''
      ['I.e., the global measures are the same for all levels, whereas the maps differ slightly. Nevertheless, ' ...
       'the data of a study should be processed with the same level. Results of a lower level (higher accuracy) ' ...
       'are kept, besides the rs-fMRI results of level 0 and of the levels 1 to 4 that are processed again for ' ...
       'the other denoising. ']
      ''
      ['Evaluation of level 0 with the NKI-RS multiband test-retest pilot (22 subjects, two sessions one week ' ...
       'apart, ICC of the sessions for the rest scans with TR 0.645, 1.4, and 2.5 s): ']
      '  measure          levels 1-4         level 0'
      '  ICC segregation  0.59/0.50/0.74     0.72/0.61/0.78'
      '  ICC edges        0.47/0.42/0.37     0.50/0.43/0.50'
      };
  else 
    pplevel             = cfg_menu;
    pplevel.tag         = 'pplevel';
    pplevel.name        = 'Preprocessing accuracy';
    pplevel.labels      = {'High reliability','Optimized','Preview'};
    pplevel.values      = {0,2,4};
    [~,li]              = min(abs([0 2 4] - def.opts.pplevel)); 
    pplevel.val         = pplevel.values(li);
    pplevel.hidden      = expert > 0; 
    pplevel.help        = { ...
      ['Accuracy and processing time of the DTI and rs-fMRI measures: "Optimized" for the final results ' ...
       '(about 9 min for a session with T1w, 2 DWI, and rs-fMRI scans) and "Preview" for a fast review ' ...
       '(about 2.5 min, with the same global measures, e.g. the white matter FA, but rougher maps). The data of ' ...
       'a study should be processed with the same accuracy. Results of the higher accuracy are kept. ' ...
       '"High reliability" (about the time of the full quality) improves the test-retest reliability of the ' ...
       'rs-fMRI measures (e.g. the ICC of the system segregation from 0.59 to 0.72 for 10 min rs-fMRI with ' ...
       'TR 0.645 s) by another denoising, i.e. its rs-fMRI measures differ from the other levels. ']};
  end

  % DTI maps of the preprocessing (see cat_io_dcm2bids_pp_dwi)
  dtimaps         = cfg_menu;
  dtimaps.tag     = 'dtimaps';
  dtimaps.name    = 'DTI maps (expert)';
  dtimaps.labels  = {'FA, DEC, and wFA','Also MD, AD, and RD'};
  dtimaps.values  = {1,2};
  dtimaps.val     = {def.opts.dtimaps};
  dtimaps.hidden  = expert < 1; 
  dtimaps.help    = { ...
    ['DTI maps of the basic preprocessing (exported by the BIDS output 3 or 5): the fractional anisotropy FA, the direction-encoded ' ...
     'color map DEC, and the normalized FA wFA (e.g. for voxel-based analyses), optionally also the mean, axial, ' ...
     'and radial diffusivity MD, AD, and RD (their white matter values are always estimated for the tables). ']
    };


  % CAT processing options
  % =======================================================================
  
  % CAT preprocessing as final step (see cat_io_dcm2bids_pp_cat)
  catrun          = cfg_menu;
  catrun.tag      = 'run';
  catrun.name     = 'CAT preprocessing';
  catrun.labels   = {'No','Yes'};
  catrun.values   = {0,1};
  catrun.val      = {def.opts.cat.run};
  catrun.help     = { ...
   ['CAT segmentation with surfaces of one T1w scan per session (the one with the best quality rating) of the ' ...
    'exported BIDS directory as final step, with further surface measures (gyrification, sulcal depth, area) and ' ...
    'the resampled and smoothed surface data (32k mesh). The results are written in an own derivatives ' ...
    'directory of the main CAT version (e.g. derivatives/CAT26), i.e. results of different CAT versions are not ' ...
    'mixed, and the SPM batches are saved there (e.g. to load them into the batch editor). Only scans without ' ...
    'results are processed. This takes about 10-30 minutes per scan. ']};

  catlong         = cfg_menu;
  catlong.tag     = 'long';
  catlong.name    = 'CAT longitudinal pipeline';
  catlong.labels  = {'No (cross-sectional)','Yes (subjects with several sessions)','Both'};
  catlong.values  = {0,1,2};
  catlong.val     = {def.opts.cat.long};
  catlong.help    = { ...
   ['Subjects with several sessions are processed by the longitudinal pipeline of CAT in the derivatives ' ...
    'directory with the suffix _long (e.g. derivatives/CAT26_long), the other subjects cross-sectionally. ' ...
    '"Both" processes all scans also cross-sectionally (e.g. for cross-sectional analyses of all sessions). ']};

  catfwhm         = cfg_entry;
  catfwhm.tag     = 'fwhm';
  catfwhm.name    = 'CAT surface smoothing (expert)';
  catfwhm.strtype = 'r';
  catfwhm.num     = [1 2];
  catfwhm.val     = {def.opts.cat.fwhm};
  catfwhm.hidden  = expert < 1;
  catfwhm.help    = {'FWHM in mm of the resampled (32k mesh) thickness and of the folding measures (gyrification, sulcal depth, area). '};

  catpp           = cfg_branch;
  catpp.tag       = 'cat';
  catpp.name      = 'CAT preprocessing';
  catpp.val       = {catrun catlong catfwhm};
  catpp.hidden    = expert < 1;
  catpp.help      = catrun.help;


  % report options
  % =======================================================================

  % participant report of each session (see cat_io_dcm2bids_participantreport)
  playout         = cfg_entry;
  playout.tag     = 'layout';
  playout.name    = 'Layouts';
  playout.strtype = 's';
  playout.num     = [0 Inf];
  playout.val     = {def.opts.participantreport.layout};
  playout.help    = { ...
   ['Letters of the report layouts, one PDF each (empty - no report, unknown letters - default "SF"): ' ...
    'M - magazine, S - sidebar, I - infographic, L - landscape, F - DZPG flyer (folded A4 sheet, duplex ' ...
    'with flip on the short edge). ']};

  plang           = cfg_entry;
  plang.tag       = 'lang';
  plang.name      = 'Languages';
  plang.strtype   = 's';
  plang.num       = [1 Inf];
  plang.val       = {strjoin(cellstr(def.opts.participantreport.lang),' ')};
  plang.help      = {['Languages of the participant report, one PDF each (e.g. "en de"), or combined in one PDF ' ...
    '(e.g. "de-en"): en, de, es, fr, it, ru, ar, zh, ja. ']};

  preport         = cfg_branch;
  preport.tag     = 'participantreport';
  preport.name    = 'Participant report';
  preport.val     = {playout plang};
  preport.help    = { ...
   ['Illustrated A4 report for the scanned person (brain images, surface, and some measures with reference ' ...
    'values), saved only in the private directory (<BIDS>-private/<BIDS>/participantsreports/<Layout>-<lang>). ' ...
    'Not for diagnostic purposes. See DCM2BIDS/readme.txt. ']};

  % quick surfaces of the segmented scan of each session (see cat_io_dcm2bids_pp_surf)
  surfrun         = cfg_menu;
  surfrun.tag     = 'run';
  surfrun.name    = 'Quick surfaces';
  surfrun.labels  = {'No','Yes'};
  surfrun.values  = {0,1};
  surfrun.val     = {def.opts.surf.run};
  surfrun.help    = { ...
   ['Fast surface reconstruction of the segmented anatomical scan of each session (about 1-2 minutes) without ' ...
    'topology correction and surface registration, as the regions are given by the volume atlas (lotter2025): ' ...
    'regional thickness, T1w intensity, area, absolute mean curvature, and sulcal depth independent of the CAT ' ...
    'version, and the surfaces for the rendering (T1w intensity, thickness, atlas, superficial WM directions of ' ...
    'the DTI, and the mean EPI of the rs-fMRI). Requires the basic preprocessing. ']};

  surfres         = cfg_entry;
  surfres.tag     = 'res';
  surfres.name    = 'Resolution of the thickness estimation (expert)';
  surfres.strtype = 'r';
  surfres.num     = [1 1];
  surfres.val     = {def.opts.surf.res};
  surfres.hidden  = expert < 1;
  surfres.help    = {['Resolution in mm of the projection-based thickness estimation (0.8 mm by default, about 2 times faster ' ...
    'than 0.5 mm as CAT, with fewer topology defects; the thickness offset of the resolution is corrected by thickness ' ...
    'phantoms, whereas 1.0 mm shifts the surface about 0.5 mm towards the WM). ']};

  surfred         = cfg_entry;
  surfred.tag     = 'reduction';
  surfred.name    = 'Surface reduction (expert)';
  surfred.strtype = 'r';
  surfred.num     = [1 1];
  surfred.val     = {def.opts.surf.reduction};
  surfred.hidden  = expert < 1;
  surfred.help    = {'Number of faces of the surface relative to CAT (1 - as CAT, 2-4 - 2 to 4 times less, e.g. for a quick review). '};

  surfvert        = cfg_entry;
  surfvert.tag    = 'reduce';
  surfvert.name   = 'Vertices of the saved surfaces (expert)';
  surfvert.strtype = 'n';
  surfvert.num    = [1 1];
  surfvert.val    = {def.opts.surf.reduce};
  surfvert.hidden = expert < 1;
  surfvert.help   = {'Number of vertices of the saved surfaces of each hemisphere (e.g. for the rendering). '};

  surfpp          = cfg_branch;
  surfpp.tag      = 'surf';
  surfpp.name     = 'Quick surfaces';
  surfpp.val      = {surfrun surfres surfred surfvert};
  surfpp.hidden   = expert < 1;
  surfpp.help     = surfrun.help;

  dtimix          = cfg_menu;
  dtimix.tag      = 'dtimix';
  dtimix.name     = 'Mixed DTI of several DWI scans (expert)';
  dtimix.labels   = {'No','Yes'};
  dtimix.values   = {0,1};
  dtimix.val      = {def.opts.dtimix};
  dtimix.hidden   = expert < 1; 
  dtimix.help     = { ...
    ['Additional DTI of all DWI scans of a session (e.g. the standard and the advanced protocol of the DZPG) with ' ...
     'the b0 and DTI shell volumes (b <= 1300 s/mm2) of all scans in the grid of the scan with the most DTI ' ...
     'volumes (rigid coregistration of the distortion-corrected b0 images, rotated gradient directions, and an ' ...
     'S0 of each scan), saved as catDCM2BIDSdwimix_* of this scan (further columns of the session table). The ' ...
     'mixed values depend on the b-values of the protocols (e.g. b850 and b1200 of the DZPG: 3% lower WM FA and ' ...
     '3% higher MD than the standard protocol), i.e. the report uses the best DWI scan. ']
    };

  protocolsubdirs         = cfg_menu;
  protocolsubdirs.tag     = 'protocolsubdirs';
  protocolsubdirs.name    = 'Use subdirectories to separate protocols (expert)';
  protocolsubdirs.labels  = {'No','Yes'}; 
  protocolsubdirs.values  = {0,1};
  protocolsubdirs.val     = {def.opts.protocolsubdirs};
  protocolsubdirs.hidden  = expert < 1; 
  protocolsubdirs.help    = { ...
    'Use subdirectories to separate the protocols of the main protocol directories. '
    };

  tolerance          = cfg_entry;   
  tolerance.tag      = 'tolerance';
  tolerance.name     = 'Tolerance';
  tolerance.help     = {
      'Tolerance of numeric protocol parameters in percent. The same protocol results in the same values (also for different scanner software versions), i.e., the tolerance is only required for the rounding of values (e.g. a pixel bandwidth of 2289 or 2290 Hz/px, i.e., 0.04%). Larger values would hide real changes of the protocol, e.g., an inversion time of 1000 instead of 1030 ms (3%). '
    };
  tolerance.strtype  = 'e';
  tolerance.num      = [1 1];
  tolerance.hidden   = expert<1; 
  tolerance.val      = {def.opts.tolerance};

  % rendering of slices of each scan (BIDS-report/render/..., see 
  % cat_io_dcm2bids_render): the aim is the visual identification of outliers 
  % in large sets of similar images, i.e., all scans of one image type are 
  % rendered at the same MNI positions. The default user only decides about 
  % the rendering (the rendering is relatively fast and prepares all outputs 
  % at once), the subfields are expert options to adapt the organization. 
  rsource         = cfg_menu;
  rsource.tag     = 'source';
  rsource.name    = 'Data (expert)';
  rsource.labels  = {'Raw BIDS data','Derivatives (catDCM2BIDS)','Both'};
  rsource.values  = {1,2,3};
  rsource.val     = {def.opts.render.source};
  rsource.hidden  = expert<1;
  rsource.help    = {
    'Render the raw BIDS images, the derivatives (e.g. the segmentation), or both. '};

  rsessions         = cfg_menu;
  rsessions.tag     = 'sessions';
  rsessions.name    = 'Sessions (expert)';
  rsessions.labels  = {'Only first session per subject','All sessions'};
  rsessions.values  = {1,0};
  rsessions.val     = {def.opts.render.sessions};
  rsessions.hidden  = expert<1;
  rsessions.help    = {
    'Render only the first session of each subject or all sessions. '};

  rslicemode        = cfg_menu;
  rslicemode.tag    = 'slicemode';
  rslicemode.name   = 'MNI registration (expert)';
  rslicemode.labels = {'Affine','Rigid'};
  rslicemode.values = {'mni','mnirigid'};
  rslicemode.val    = {def.opts.render.slicemode};
  rslicemode.help   = {
   ['The slices are defined in MNI space using the affine registration of the session ' ...
    '(from the CAT-SPM-PVM segmentation or an additional affine registration of an anatomical scan), ' ...
    'either with the full affine transformation that also scales the brain to a similar size ' ...
    '(default) or only its rigid part that keeps the original size. Scans without registration ' ...
    'are not rendered (black tile marked by "no MNI"). ' ...
    'Colored lines show the coordinate planes of the original (scanner) space: x=0 (red), y=0 (green), and z=0 (blue). ']
    };

  rsort           = cfg_menu;
  rsort.tag       = 'sort';
  rsort.name      = 'Order of scans (expert)';
  rsort.labels    = {'Subject and session name','Quality rating (worst first)'};
  rsort.values    = {'name','SQR'};
  rsort.val       = {def.opts.render.sort};
  rsort.hidden    = expert<1;
  rsort.help      = {
   ['Order of the scans on the overview and scan-row pages, either by subject and session name, ' ...
    'or the subjects by their worst overall quality rating (SQR) with unrated subjects at the end. ' ...
    'The sessions of a subject stay together in both cases. Note that the order by rating can ' ...
    'differ between image types and that the rating cannot be fully trusted. ']};

  % R1: overview pages with one slice per scan
  rtiles          = cfg_menu;
  rtiles.tag      = 'tiles';
  rtiles.name     = 'Overview tiles per page (expert)';
  rtiles.labels   = {'3x4','4x5','5x7','6x8'};
  rtiles.values   = {[3 4],[4 5],[5 7],[6 8]};
  rtiles.val      = {def.opts.render.tiles};
  rtiles.hidden   = expert<1;
  rtiles.help     = {
    'Number of tiles (columns x rows) per overview page in A4 portrait format. '};

  rslorient        = cfg_menu;
  rslorient.tag    = 'orient';
  rslorient.name   = 'Orientation';
  rslorient.labels = {'Axial','Coronal','Sagittal'};
  rslorient.values = {3,2,1};
  rslorient.val    = {3};
  rslorient.help   = {'Orientation of the slice. '};

  rslpos           = cfg_entry;
  rslpos.tag       = 'pos';
  rslpos.name      = 'Position (mm)';
  rslpos.strtype   = 'r';
  rslpos.num       = [1 1];
  rslpos.val       = {10};
  rslpos.help      = {'MNI coordinate of the slice in mm, i.e., x for sagittal, y for coronal, and z for axial slices. '};

  rslice           = cfg_branch;
  rslice.tag       = 'slices'; % the repeat is harvested with this tag as structure array
  rslice.name      = 'Slice';
  rslice.val       = {rslorient, rslpos};
  rslice.help      = {'Orientation and MNI position of a slice. '};

  % default slices (axial z=10, coronal y=0, and sagittal x=0)
  defsl  = def.opts.render.slices; 
  rslval = cell(1,size(defsl,1)); 
  for si = 1:size(defsl,1)
    rslo = rslorient; rslo.val = {defsl(si,1)}; 
    rslp = rslpos;    rslp.val = {defsl(si,2)}; 
    rslval{si} = rslice; rslval{si}.val = {rslo, rslp}; 
  end
  rslices          = cfg_repeat;
  rslices.tag      = 'slices';
  rslices.name     = 'Overview slices (expert)';
  rslices.values   = {rslice};
  rslices.val      = rslval;
  rslices.num      = [0 Inf];
  rslices.hidden   = expert<1;
  rslices.help     = {
   ['Slices of the overview pages, where each slice gives its own pages with one tile per scan. ' ...
    'The overview pages give a very brief overview of many images but are biased by the selected ' ...
    'slice, i.e., they are useful for a rough global review. The default slices are ' ...
    'axial z=10 (basal ganglia and ventricles), coronal y=0 (subcortical structures), and ' ...
    'sagittal x=0 (between the hemispheres, shows the offset of the origin; x=30 for EPI images, i.e. ' ...
    'func, dwi, and perf, as the midline shows little of their lower resolution). Further interesting ' ...
    'slices are coronal y=-60 (symmetric cut through the cerebellum) and sagittal x=-30 and x=30 ' ...
    '(frontal, parietal, temporal, and cerebellar areas and especially the hippocampus of both ' ...
    'hemispheres). No slice means no overview pages. Each tile shows the subject, the session with the ' ...
    'quality rating, and the scan (e.g. the acquisition label with series number and protocol). ']};
  clear defsl rslval rslo rslp si

  % R2: scan-row pages with one row of slices per scan
  rrows           = cfg_menu;
  rrows.tag       = 'rows';
  rrows.name      = 'Scan-row pages (expert)';
  rrows.labels    = {'No','Yes'};
  rrows.values    = {0,1};
  rrows.val       = {def.opts.render.rows};
  rrows.hidden    = expert<1;
  rrows.help      = {
   ['Pages of each image type with one row per scan. Each scan has a header with its BIDS filename ' ...
    'followed by an information panel (quality ratings, image size, acquisition parameters, and ' ...
    'registration) and the slices axial z=10, sagittal x=0 (x=30 for EPI images), and coronal y=0. ' ...
    'There are 6 scans per A4 portrait page. ']};

  % R3: subject reports with all scans of a subject
  rsubjects        = cfg_menu;
  rsubjects.tag    = 'subjects';
  rsubjects.name   = 'Subject reports (expert)';
  rsubjects.labels = {'No','Yes'};
  rsubjects.values = {0,1};
  rsubjects.val    = {def.opts.render.subjects};
  rsubjects.hidden = expert<1;
  rsubjects.help   = {
   ['One PDF file per subject (BIDS-report/render/[protocol/]subjects/render_sub-*.pdf) and per session ' ...
    '(BIDS-report/render/[protocol/]sessions/render_sub-*_ses-*.pdf) with the scan ' ...
    'rows (as the scan-row pages) of selected images of the subject: the original anatomical scans of the ' ...
    'segmentation (e.g. T1w), the label map of the segmentation, the normalized GM map, the ' ...
    'direction-encoded color map of the DWI on the T1w, and the mean EPI with the network of the rs-fMRI ' ...
    '(similar images of several scans together), otherwise all scans ordered by session, datatype (anat, ' ...
    'dwi, func, perf, others), and name. Field maps are not rendered. ']};

  norender        = cfg_const;
  norender.tag    = 'norender';
  norender.name   = 'No';
  norender.val    = {0};
  norender.help   = {'No rendering. '};

  dorender        = cfg_branch;
  dorender.tag    = 'render';
  dorender.name   = 'Yes';
  dorender.val    = {rsource, rsessions, rslicemode, rsort, rtiles, rslices, rrows, rsubjects};
  dorender.help   = {'Render slices of each scan. '};
  
  if expert
    render          = cfg_choice;
    render.tag      = 'render';
    render.name     = 'Render slices';
    render.values   = {norender, dorender};
    if def.opts.render.run, render.val = {dorender}; else, render.val = {norender}; end
  else
    render        = cfg_menu;
    render.tag    = 'render';
    render.name   = 'Render reports';
    render.labels = {'No','Yes'};
    render.values = {0,1};
    render.val    = {1};
    render.hidden = true; % it is nearly always required/helpful and relative cheap
    render.help   = {'Render slices of each scan. '};
  end
  render.help     = {
   ['Render slices of each scan in MNI space into PNG pages in the BIDS-report directory ' ...
    '(BIDS-report/render/[protocol/]datatype/subtype/) for the visual identification of outliers ' ...
    'in large sets of similar images. The scans of each image type are shown (1) on overview pages ' ...
    'with one slice per scan (one set of pages per slice) and (2) on scan-row pages with three ' ...
    'slices and further information per scan. In addition, (3) a PDF report per subject shows ' ...
    'the scan rows of all scans of the subject. ' ...
    'The labels are colored by the overall quality rating. 4D data is represented by its first volume. ']};


  % further possible parameter:
  %%%%%%%%  
  % - avoid/add BIDS field in the JSON files to further specify anonymizing settings?
  %   as string with +SubjectID or -SubjectID 
  % - use the Database as Project name also in the SubjectID
  %   > handling of multiple studies by dictionary
  % - flat to recode subjectIDs 
  %%%%%%%%  
 


  % dataset description (dataset_description.json, README.md) and phenotypic 
  % data of the study (templates and examples of DCM2BIDS/studies)
  % =======================================================================
  dsstudy          = cfg_files;
  dsstudy.tag      = 'study';
  dsstudy.name     = 'Study JSON';
  dsstudy.filter   = 'any';
  dsstudy.ufilter  = '.*\.(json|JSON)$';
  dsstudy.num      = [0 1];
  dsstudy.val      = {def.dataset.study};
  dsstudy.help     = {
   ['JSON file with the description of the BIDS dataset (dataset_description.json, e.g. Name, License, Authors, ' ...
    'Acknowledgements, and Funding). Copy DCM2BIDS/studies/template/study.json (or the file of an example study, ' ...
    'e.g. studies/ADNI4) to your study, fill in the fields, and select it here. Empty fields are not written. ' ...
    'An optional colormap.json in the same directory defines the design of the report figure (e.g. studies/DZPG). ']
    };

  dsreadme         = cfg_files;
  dsreadme.tag     = 'README';
  dsreadme.name    = 'Study README';
  dsreadme.filter  = 'any';
  dsreadme.ufilter = '.*\.(txt|md|TXT|MD)$';
  dsreadme.num     = [0 1];
  dsreadme.val     = {def.dataset.README};
  dsreadme.help    = {
   ['Text file (txt/md) with the description of the study for the README.md of the BIDS dataset ("<Name>" is ' ...
    'replaced by the name of the dataset). Copy DCM2BIDS/studies/template/readme.txt to your study and extend it. ']
    };

  % phenotypic data of the sessions (see cat_io_dcm2bids_phenotypic)
  dspheno          = cfg_files;
  dspheno.tag      = 'phenotypic';
  dspheno.name     = 'Phenotypic data tables';
  dspheno.filter   = 'any';
  dspheno.ufilter  = '.*\.(csv|tsv|CSV|TSV)$';
  dspheno.num      = [0 Inf];
  dspheno.val      = {{''}};
  dspheno.help     = {
   ['CSV/TSV tables with data of the sessions (e.g. group, diagnosis, or scores) that are added to the BIDS sessions ' ...
    'files. The rows are matched to the sessions by their key columns (participantID, name, birth date, scan date, ' ...
    'or visit), which are not exported, but please check the other columns for personal data. Key values can be ' ...
    'patterns, e.g. a first row with "*" gives the defaults of all sessions. ']
    ''
   ['See DCM2BIDS/studies/template/phenotype.csv (with its column description phenotype.json) and ' ...
    'DCM2BIDS/readme.txt for the matching rules. ']
    };

  dsphenodict         = cfg_files;
  dsphenodict.tag     = 'phenotypicdict';
  dsphenodict.name    = 'Phenotype dictionary';
  dsphenodict.filter  = 'any';
  dsphenodict.ufilter = '.*\.(json|JSON)$';
  dsphenodict.num     = [0 1];
  dsphenodict.val     = {def.dataset.phenotypicdict};
  dsphenodict.hidden  = expert<1;
  dsphenodict.help    = {
   ['JSON file for a common coding of the phenotypic tables of different studies, i.e. column names and values are ' ...
    'renamed (e.g. gender -> sex, weiblich -> F, CN -> NC). The default DCM2BIDS/studies/phenotype_dictionary.json ' ...
    'covers organizationName, studyName, participantGroup, sex, and handedness (copy and extend it if required). ']
    };

  dsphenokeys         = cfg_entry;
  dsphenokeys.tag     = 'phenotypickeys';
  dsphenokeys.name    = 'Key columns of the phenotypic tables';
  dsphenokeys.strtype = 'n';
  dsphenokeys.num     = [0 Inf];
  dsphenokeys.val     = {def.dataset.phenotypickeys};
  dsphenokeys.hidden  = true; 
  dsphenokeys.help    = {
   ['Numbers of the key columns of the phenotypic data tables for the matching to the sessions, e.g. 1:3 for name, ' ...
    'surname, and scan date. Empty: detection of the key columns by their names (see the help of the tables). ' ...
    'Key columns with other names are dates (scan or birth date), visits (numbers up to 99), or names. ']
    };

  dataset          = cfg_branch;
  dataset.tag      = 'dataset';
  dataset.name     = 'Study setup';
  dataset.val      = {dsstudy, dsreadme, protocoldir, dsphenodict, dspheno, dsphenokeys, centerdict};
  dataset.help     = {
   ['MRI protocols, description, and phenotypic data of the study, i.e. the tested protocols, the ' ...
    'dataset_description.json and README.md of the BIDS dataset, and the data of the sessions. Templates and ' ...
    'examples (ADNI4, DZPG, NKI) are given in DCM2BIDS/protocols and DCM2BIDS/studies (see DCM2BIDS/readme.txt). ']};


  % main fields
  % =======================================================================
  % report figure (see cat_io_dcm2bids_reportfig): by default the design of
  % the study (colormap.json of the study directory) or CAT_bright, other 
  % designs of DCM2BIDS/colormaps only for experts
  Pdes            = dir(fullfile(fileparts(mfilename('fullpath')),'DCM2BIDS','colormaps','*.json'));
  dnames          = regexprep({Pdes.name},'\.json$','');
  rdesign         = cfg_menu;
  rdesign.tag     = 'design';
  rdesign.name    = 'Designs (expert)';
  rdesign.labels  = [{'Study design'} strrep(dnames,'_',' ') {'All designs'}];
  rdesign.values  = [{{'study'}} cellfun(@(d) {d},dnames,'UniformOutput',false) {[{'study'} dnames]}];
  ddef            = cellstr(def.opts.reportfig.design);
  if ~any(cellfun(@(v) isequal(v,ddef),rdesign.values))
    rdesign.labels = [{'Default designs'} rdesign.labels]; rdesign.values = [{ddef} rdesign.values];
  end
  rdesign.val     = {ddef};
  rdesign.hidden  = expert < 1;
  rdesign.help    = {
   ['Designs of the report figure (one PDF per design): the study design is the colormap.json of the study ' ...
    'directory (directory of the Study JSON, e.g. DCM2BIDS/studies/DZPG), otherwise the bright CAT design. ' ...
    'See DCM2BIDS/readme.txt. ']};

  reportfig       = cfg_branch;
  reportfig.tag   = 'reportfig';
  reportfig.name  = 'Report figure (expert)';
  reportfig.val   = {rdesign};
  reportfig.hidden = expert < 1;
  reportfig.help  = {
   ['A4 pages with the diagrams of the report tables of each BIDS directory (overview and one page per site): ' ...
    'number of sessions per month and per site, age and sex of the subjects, brain measures by age, sample ' ...
    'homogeneity, and quality ratings (see cat_io_dcm2bids_reportfig). ']};

  reportxlsx         = cfg_menu;
  reportxlsx.tag     = 'reportxlsx';
  reportxlsx.name    = 'Excel report tables (expert)';
  reportxlsx.labels  = {'Fixed colors','Color scale','None'};
  reportxlsx.values  = {'fixed','scale','none'};
  reportxlsx.val     = {def.opts.reportxlsx};
  reportxlsx.hidden  = expert < 1;
  reportxlsx.help    = {
   ['Excel file of the report tables (<BIDS>-report/report_<BIDS>.xlsx) with colored ratings: fixed colors ' ...
    '(as the report figure) or a color scale (conditional formatting, e.g. of Google Sheets). ']};

  opts            = cfg_branch;
  opts.tag        = 'opts';
  opts.name       = 'Options';
  opts.val        = { anonymize, tolerance, ...
                      preprocessing, pplevel, dtimaps, dtimix, surfpp, catpp, ... 
                      agelimit, ...
                      exportmode, ...
                      gzipi, gzipe, ...
                      output, dicomexport, ...
                      protocolsubdirs, subIDform, ...
                      ... reports fields
                      render, reportfig, preport, reportxlsx};
  opts.help       = {['Parameters to control the processing and output of ' ...
                      'the converted data and its export to BIDS. ']}; 


  % batch
  % =======================================================================
  dcm2bids        = cfg_exbranch;
  dcm2bids.tag    = 'dcm2bids';
  dcm2bids.name   = 'DICOM2BIDS';
  dcm2bids.prog   = @cat_io_dcm2bids;
  dcm2bids.vout   = @vout_io_dcm2bids;
  dcm2bids.val    = {datadir, outdir, subdir, dataset, opts, nproc}; 
  dcm2bids.help   = { ...
   ['This batch uses DCM2NIIX to convert DICOM into NIFTI images with JSON sidecars. ' ...
    'It stores the converted data in the "cat_DCM2BIDSdb" subdirectory and allows pseudoymized BIDS export. ']
   ['It allows filtering for specific MRI protocols defined as JSONs within a "protocol directory". ' ...
    'Examples for the ADNI, NKI, and DZPG can be found in the DCM2BIDS/protocols subdirectory, and the setup ' ...
    'of a study is described in DCM2BIDS/readme.txt (see also the CAT manual). ']
   ['The batch also applies the SPM anonymization routine, runs a basic image quality control and preprocessing ' ...
    'that are used to create CSV/TSV tables and render PNG/PDF reports. ']
    ''
   ['The anonymized DICOM export (option) writes the DICOM files of the imported scans with cleaned headers and ' ...
    'defaced images as zip files of the sessions, e.g. to transfer the data to a central site that runs this batch again. ']
    'THE DICOM EXPORT IS NOT AN ARCHIVE OR BACKUP OF THE ORIGINAL DATA, AS THE HEADERS ARE CLEANED AND THE IMAGES ARE DEFACED! '
    ''
   ['Partial processing: the batch always runs the whole pipeline (import, protocol test, anonymization, BIDS ' ...
    'export, QC, preprocessing, report tables, report figure, and rendering), where the internal database works as ' ...
    'cache, i.e. a new run only processes new or changed data. There are no separate batches for parts of the ' ...
    'pipeline (yet), but the typical cases can be covered as follows: ']
   ['  (1) QC, preprocessing, report tables, and rendering of BIDS data (e.g. BIDS raw data shared by other sites): ' ...
    'select the BIDS directory as input. The dataset is imported into the database of this output and processed like ' ...
    'DICOM data, i.e. with the BIDS names of this batch (new subject, session, and acquisition labels). The dataset ' ...
    'directory defines the site of its subjects, i.e. datasets with the same directory name (e.g. "BIDS" of several ' ...
    'sites) should be renamed before (or imported into separate outputs) to avoid that they are merged. ']
   ['  (2) Report figure of existing report tables (e.g. with another design): ' ...
    'cat_io_dcm2bids_reportfig(''writeReportFigure'',outdir,job) (command line), with the report tables in ' ...
    'outdir/<BIDSdir>-report/tables/<BIDSsubdir> and the settings of the job of these tables (BIDS directory names, ' ...
    'table format, scan types, and designs). Tables of different outputs (e.g. sites) are not merged, as the z-scores ' ...
    'and models are estimated within each output. ']
    };
end
function cdep = vout_io_dcm2bids(job)
%vout_io_dcm2bids. Dependencies for the converted raw BIDS images.
%  SPM defines the dependencies before the batch runs, i.e. without knowing
%  the data. Therefore, a fixed list of BIDS datatypes and suffixes is used
%  (see cat_io_dcm2bids('outputs')) that may also be empty after processing.
%  4D images are given as files (no volume expansion). 

  % gzipped output files (CAT can read them, but most SPM functions not)
  gz = '';
  if job.opts.gzipe, gz = ' (.gz)'; end

  out  = cat_io_dcm2bids('outputs'); 
  cdep = cfg_dep; ci = 0; 
  dts  = fieldnames(out); 
  for di = 1:numel(dts)
    sxs = fieldnames(out.(dts{di})); 
    for si = 1:numel(sxs)
      ci = ci + 1; 
      if ci > 1, cdep(ci) = cfg_dep; end
      cdep(ci).sname      = sprintf('%s %s%s', dts{di}, sxs{si}, gz);
      cdep(ci).src_output = substruct('.',dts{di},'.',sxs{si});
      cdep(ci).tgt_spec   = cfg_findspec({{'filter','image','strtype','e'}});
    end
  end
end
