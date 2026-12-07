"""Command-line application: python -m coconut_ng or `coconut`."""
from __future__ import annotations
import argparse
from pathlib import Path
import json
import sys
from collections import Counter
from . import __version__
from .data import read_ccplus,read_dimers_tsv,write_dimers_tsv
from .training import train_model,load_model,evaluate_model,check_external_overlap
from .inference import predict_pair,load_pcoil,scan_alignments,chain_alignments,write_alignment_tsv
from .geometry import CoiledCoilParameters,build_ca_model,write_ca_pdb
from .structure_compare import compare_pdb_ca
from .interpretation import independent_permutation_importance,write_importance_tsv
from .similarity import cluster_dimers,holdout_cluster_audit
from .ablation import run_ablation,VARIANTS
from .bias_benchmark import run_bias_benchmark
from .manuscript import reproduce_legacy_cv


def _dataset(p, require_labels=True):
    if p.is_dir():
        return read_ccplus(p, legacy_trim=False)  # label-neutral preparation for safe training
    return read_dimers_tsv(p,require_labels=require_labels)


def build_parser():
    parser=argparse.ArgumentParser(prog='coconut',description='Retrainable COCONUT orientation and Cα modeling toolkit')
    parser.add_argument('--version',action='version',version=f'COCONUT {__version__}')
    sub=parser.add_subparsers(dest='command',required=True)
    data=sub.add_parser('prepare',help='convert legacy eight-file CC+ dataset to readable TSV')
    data.add_argument('--input',required=True,type=Path)
    data.add_argument('--out',required=True,type=Path)
    data.add_argument('--legacy-trim',action='store_true',help='historical label-dependent trimming; NOT suitable for leak-safe CV')

    original=sub.add_parser('reproduce-manuscript',help='reproduce HISTORICAL reported RF metrics; global-feature leakage caveat')
    original.add_argument('--out',type=Path,default=Path('results/manuscript_reproduction'))
    original.add_argument('--matrix',type=Path,help='original 114-feature matrix from the legacy archive')
    original.add_argument('--folds',type=int,nargs='+',choices=(2,5,10),default=[2,5,10])
    original.add_argument('--jobs',type=int,default=2)
    original.add_argument('--seed',type=int,default=1)

    train=sub.add_parser('train',help='refit leakage-safe feature extractor and Random Forest')
    train.add_argument('--data',required=True,type=Path,help='CC+ folder or labeled TSV')
    train.add_argument('--out',required=True,type=Path)
    train.add_argument('--folds',type=int,default=5)
    train.add_argument('--trees',type=int,default=100)
    train.add_argument('--seed',type=int,default=1)
    train.add_argument('--jobs',type=int,default=-1)
    train.add_argument('--groups',choices=('pdb','sequence','none'),default='sequence')
    train.add_argument('--identity',type=float,default=.70,help='sequence clustering identity when --groups sequence')
    train.add_argument('--coverage',type=float,default=.80,help='sequence clustering minimum shorter-strand coverage')
    train.add_argument('--min-aligned',type=int,default=11)
    train.add_argument('--no-cv',action='store_true',help='fast exploratory fit; no CV claim')
    train.add_argument('--allow-label-trimmed-tsv',action='store_true',help='EXPLORATORY ONLY: override documented unsafe input provenance')

    clustering=sub.add_parser('cluster',help='group dimers by PDB and ungapped sequence similarity')
    clustering.add_argument('--data',required=True,type=Path)
    clustering.add_argument('--out',required=True,type=Path,help='output TSV listing original IDs and clusters')
    clustering.add_argument('--identity',type=float,default=.70)
    clustering.add_argument('--coverage',type=float,default=.80)
    clustering.add_argument('--min-aligned',type=int,default=11)

    ablate=sub.add_parser('ablate',help='compare molecular feature groups on identical held-out CV folds')
    ablate.add_argument('--data',required=True,type=Path,help='TRAINING split only, not final holdout')
    ablate.add_argument('--out',required=True,type=Path)
    ablate.add_argument('--groups',choices=('sequence','pdb','none'),default='sequence')
    ablate.add_argument('--identity',type=float,default=.70)
    ablate.add_argument('--coverage',type=float,default=.80)
    ablate.add_argument('--min-aligned',type=int,default=11)
    ablate.add_argument('--folds',type=int,default=5)
    ablate.add_argument('--trees',type=int,default=100)
    ablate.add_argument('--seed',type=int,default=1)
    ablate.add_argument('--jobs',type=int,default=-1)
    ablate.add_argument('--bootstrap',type=int,default=500,help='paired cluster-bootstrap replicates')
    ablate.add_argument('--variants',nargs='+',choices=VARIANTS,default=list(VARIANTS))

    bias=sub.add_parser('benchmark-bias',help='paired logistic vs standard RF vs stratum-weighted RF on identical CV folds')
    bias.add_argument('--data',required=True,type=Path,help='938-row training TSV; do not use the 211 holdout')
    bias.add_argument('--out',required=True,type=Path)
    bias.add_argument('--fold-assignments',type=Path,help='existing ablation fold_assignments.tsv to guarantee identical folds')
    bias.add_argument('--folds',type=int,default=5)
    bias.add_argument('--trees',type=int,default=100)
    bias.add_argument('--seed',type=int,default=1)
    bias.add_argument('--jobs',type=int,default=2)
    bias.add_argument('--identity',type=float,default=.70)
    bias.add_argument('--coverage',type=float,default=.80)
    bias.add_argument('--min-aligned',type=int,default=11)
    bias.add_argument('--bootstrap',type=int,default=1500)

    audit=sub.add_parser('audit-similarity',help='check sequence overlap of a pre-existing training / holdout split')
    audit.add_argument('--train',required=True,type=Path)
    audit.add_argument('--test',required=True,type=Path)
    audit.add_argument('--out',required=True,type=Path)
    audit.add_argument('--identity',type=float,default=.70)
    audit.add_argument('--coverage',type=float,default=.80)
    audit.add_argument('--min-aligned',type=int,default=11)

    ev=sub.add_parser('evaluate',help='evaluate labeled independent dimers')
    ev.add_argument('--model',required=True,type=Path)
    ev.add_argument('--data',required=True,type=Path)
    ev.add_argument('--out',type=Path)
    ev.add_argument('--allow-overlap',action='store_true',help='exploratory evaluation only')

    predict=sub.add_parser('predict',help='classify known-register equal-length dimer')
    predict.add_argument('--model',required=True,type=Path)
    for k in ('seq1','hep1','seq2','hep2'):
        predict.add_argument('--'+k,required=True)
    predict.add_argument('--ambiguity',type=float,default=0.1)

    scan=sub.add_parser('scan',help='rank possible P and AP sliding-window pairings')
    scan.add_argument('--model',required=True,type=Path)
    scan.add_argument('--pcoil1',required=True,type=Path)
    scan.add_argument('--pcoil2',required=True,type=Path)
    scan.add_argument('--out',type=Path)
    scan.add_argument('--cutoff',type=float,default=0.2)
    scan.add_argument('--window',type=int,default=18)
    scan.add_argument('--top',type=int,default=50)
    scan.add_argument('--max-candidates',type=int,default=10000)
    scan.add_argument('--chain',choices=('parallel','antiparallel'),help='heuristic nonoverlapping chain')

    model=sub.add_parser('build',help='write idealized parallel n-stranded C-alpha PDB')
    model.add_argument('--sequence',help='one sequence repeated for all strands')
    model.add_argument('--sequences',help='comma-separated per-strand sequences (overrides --sequence)')
    model.add_argument('--strands',type=int,default=2)
    model.add_argument('--parameters',type=Path,help='legacy .par file')
    model.add_argument('--register',default='a')
    model.add_argument('--out',required=True,type=Path)
    importance=sub.add_parser('importance',help='permutation feature importance on independent labeled dimers')
    importance.add_argument('--model',required=True,type=Path)
    importance.add_argument('--data',required=True,type=Path)
    importance.add_argument('--out',required=True,type=Path)
    importance.add_argument('--repeats',type=int,default=5)
    importance.add_argument('--top',type=int,default=20)
    importance.add_argument('--jobs',type=int,default=1)
    rmsd=sub.add_parser('rmsd',help='Kabsch C-alpha RMSD to a reference PDB')
    rmsd.add_argument('--reference',required=True,type=Path)
    rmsd.add_argument('--model',required=True,type=Path)
    rmsd.add_argument('--reference-chain')
    rmsd.add_argument('--model-chain')
    rmsd.add_argument('--by-order',action='store_true',help='requires verified residue correspondence')
    # Plotting is intentionally an optional, post-processing-only layer.
    plots=sub.add_parser('plot',help='export scientific plots from existing outputs (requires matplotlib)')
    plot_sub=plots.add_subparsers(dest='plot_type',required=True)

    al=plot_sub.add_parser('alignment',help='plot parallel/antiparallel candidate segments from scan TSV')
    al.add_argument('--input',required=True,type=Path,help='scan output TSV')
    al.add_argument('--out',required=True,type=Path,help='PNG/PDF/SVG figure')
    al.add_argument('--orientation',choices=('both','parallel','antiparallel'),default='both')
    al.add_argument('--chain',type=Path,help='optional selected-segment TSV overlay')
    al.add_argument('--max-segments',type=int)

    hm=plot_sub.add_parser('heatmaps',help='plot orientation-stratified amino-acid pair frequency heatmaps')
    hm.add_argument('--data',required=True,type=Path,help='labeled CC+ folder or TSV')
    hm.add_argument('--out-dir',required=True,type=Path)
    hm.add_argument('--format',choices=('png','pdf','svg'),default='png')

    ad=plot_sub.add_parser('density',help='plot descriptive atomic-density score distributions')
    ad.add_argument('--data',required=True,type=Path)
    ad.add_argument('--out',required=True,type=Path)

    ds=plot_sub.add_parser('dataset',help='plot dimer-length and hex-pair-count distributions')
    ds.add_argument('--data',required=True,type=Path)
    ds.add_argument('--out',required=True,type=Path)

    val=plot_sub.add_parser('validation',help='plot ROC, confusion, and class scores from OOF TSV')
    val.add_argument('--oof',required=True,type=Path,help='cv_out_of_fold.tsv')
    val.add_argument('--out-dir',required=True,type=Path)
    val.add_argument('--data',type=Path,help='labeled CC+ folder or TSV for length plot')
    val.add_argument('--format',choices=('png','pdf','svg'),default='png')

    imp=plot_sub.add_parser('importance',help='plot precomputed feature-permutation importance TSV')
    imp.add_argument('--input',required=True,type=Path)
    imp.add_argument('--out',required=True,type=Path)
    imp.add_argument('--top',type=int,default=20)

    allp=plot_sub.add_parser('all',help='generate dataset, heatmap, ADS, OOF and optional scan plots')
    allp.add_argument('--data',required=True,type=Path)
    allp.add_argument('--oof',type=Path)
    allp.add_argument('--scan',type=Path)
    allp.add_argument('--out-dir',required=True,type=Path)
    allp.add_argument('--format',choices=('png','pdf','svg'),default='png')

    manuscript=plot_sub.add_parser('manuscript',
        help='reproduce legacy v2 manuscript plotting settings and restore original PDFs')
    manuscript.add_argument('--legacy-zip',type=Path,required=True,
        help='COCONUT_v2.zip or figure-only input ZIP containing archived plots and source distributions')
    manuscript.add_argument('--data',type=Path,
        help='optional data/ccplus_legacy for legacy-style Figure 1D/E')
    manuscript.add_argument('--out-dir',type=Path,required=True)
    manuscript.add_argument('--originals-only',action='store_true',
        help='only recover byte-identical original v2 PDF panels; do not regenerate')

    return parser


def main(argv=None):
    p=build_parser();args=p.parse_args(argv)
    try:
        if args.command=='plot':
            from .plotting import (plot_alignment,plot_heatmaps,plot_density,
                                   plot_dataset,plot_validation,plot_importance)
            outputs=[]
            if args.plot_type=='manuscript':
                from .manuscript_plots import make_manuscript_figures
                report=make_manuscript_figures(
                    args.legacy_zip,args.out_dir,data_dir=args.data,
                    originals_only=args.originals_only)
                print(f"Recovered {report['archived_originals_n']} original figure PDFs")
                print(f"Regenerated {report['regenerated_n']} legacy-styled plots")
                print(f"Provenance: {args.out_dir / 'provenance.json'}")
                return
            if args.plot_type=='alignment':
                outputs=[plot_alignment(args.input,args.out,orientation=args.orientation,
                                        chain_tsv=args.chain,max_segments=args.max_segments)]
            elif args.plot_type=='heatmaps':
                outputs=plot_heatmaps(args.data,args.out_dir,fmt=args.format)
            elif args.plot_type=='density':
                outputs=[plot_density(args.data,args.out)]
            elif args.plot_type=='dataset':
                outputs=[plot_dataset(args.data,args.out)]
            elif args.plot_type=='validation':
                outputs=plot_validation(args.oof,args.out_dir,data=args.data,fmt=args.format)
            elif args.plot_type=='importance':
                outputs=[plot_importance(args.input,args.out,top=args.top)]
            elif args.plot_type=='all':
                out=args.out_dir
                outputs=[plot_dataset(args.data,out/f'dataset_distributions.{args.format}'),
                         plot_density(args.data,out/f'ads_density.{args.format}')]
                outputs+=plot_heatmaps(args.data,out,fmt=args.format)
                if args.oof:
                    outputs+=plot_validation(args.oof,out/'validation',data=args.data,fmt=args.format)
                if args.scan:
                    outputs.append(plot_alignment(args.scan,out/f'alignment.{args.format}'))
            for path in outputs:print(f'Wrote plot: {path}')
        elif args.command=='reproduce-manuscript':
            report=reproduce_legacy_cv(out=args.out,folds=args.folds,jobs=args.jobs,
                                       matrix=args.matrix,seed=args.seed)
            for k,v in report['folds'].items():
                print(f'{k}-fold historic: mean ACC={v["mean_fold_accuracy"]:.5f}, MCC={v["mean_fold_mcc"]:.5f}')
            print('WARNING: Historic metrics use globally precomputed features; not leakage-free.')
            print(f'Report: {args.out / "legacy_cv_report.json"}')
        elif args.command=='prepare':
            records=read_ccplus(args.input,legacy_trim=args.legacy_trim) if args.input.is_dir() else _dataset(args.input)
            args.out.parent.mkdir(parents=True,exist_ok=True)
            write_dimers_tsv(records,args.out)
            provenance={'source':str(args.input),'label_dependent_trimming':bool(args.legacy_trim),
                        'protocol':'legacy_label_trimmed' if args.legacy_trim else 'label_neutral',
                        'n_dimers':len(records)}
            manifest=args.out.with_name(args.out.name+'.provenance.json')
            manifest.write_text(json.dumps(provenance,indent=2)+'\n')
            print(f'Wrote {len(records)} dimers to {args.out}; provenance: {manifest}')
        elif args.command=='cluster':
            import csv
            records=_dataset(args.data)
            groups=cluster_dimers(records,identity=args.identity,coverage=args.coverage,
                                  min_aligned=args.min_aligned)
            args.out.parent.mkdir(parents=True,exist_ok=True)
            with args.out.open('w',newline='') as f:
                w=csv.writer(f,delimiter='\t')
                w.writerow(['id','pdb_group','sequence_cluster','label'])
                for d,c in zip(records,groups.ids):
                    w.writerow([d.id,d.pdb_group,c,d.label])
            summary_path=args.out.with_suffix('.summary.json')
            summary_path.write_text(json.dumps(groups.summary,indent=2)+'\n')
            print(json.dumps(groups.summary,indent=2))
            print(f'Wrote {args.out} and {summary_path}')
        elif args.command=='ablate':
            records=_dataset(args.data)
            if any(d.label is None for d in records):
                raise ValueError('Ablation dataset requires orientation labels')
            print(f'Ablating {len(records)} records, groups={args.groups}',flush=True)
            result=run_ablation(records,args.out,group_by=args.groups,
                    identity=args.identity,coverage=args.coverage,min_aligned=args.min_aligned,
                    folds=args.folds,trees=args.trees,seed=args.seed,jobs=args.jobs,
                    variants=tuple(args.variants),bootstrap_replicates=args.bootstrap)
            for variant,details in result['variants'].items():
                m=details['overall']
                print(f"{variant:20s} accuracy={m['accuracy']:.3f} "
                      f"balanced={m['balanced_accuracy']:.3f} "
                      f"MCC={m['mcc']:.3f} AUC={m['roc_auc']:.3f}",flush=True)
            print(f"Results: {args.out/'ablation_report.json'}")
        elif args.command=='benchmark-bias':
            records=_dataset(args.data)
            print(f'Comparing three models on {len(records)} dimers',flush=True)
            report=run_bias_benchmark(records,args.out,fold_assignments=args.fold_assignments,
                    folds=args.folds,trees=args.trees,seed=args.seed,jobs=args.jobs,
                    identity=args.identity,coverage=args.coverage,min_aligned=args.min_aligned,
                    bootstrap=args.bootstrap)
            for name,details in report['models'].items():
                m=details['overall']
                sg=details['subgroups']
                print(f'{name:23s} accuracy={m["accuracy"]:.3f} MCC={m["mcc"]:.3f} '
                      f'balanced={m["balanced_accuracy"]:.3f} AUC={m["roc_auc"]:.3f} '
                      f'P-different={sg["P_different"]["accuracy"]:.3f}',flush=True)
            print(f'Report: {args.out/"bias_benchmark_report.json"}',flush=True)
        elif args.command=='audit-similarity':
            tr=_dataset(args.train);te=_dataset(args.test)
            report=holdout_cluster_audit(tr,te,identity=args.identity,
                       coverage=args.coverage,min_aligned=args.min_aligned)
            args.out.parent.mkdir(parents=True,exist_ok=True)
            args.out.write_text(json.dumps(report,indent=2)+'\n')
            print(f"{report['holdout_dimers_linked_to_training']} / "
                  f"{report['holdout_n']} holdout dimers share a sequence cluster "
                  f"with training. Details: {args.out}")
        elif args.command=='train':
            records=_dataset(args.data)
            if args.data.is_dir():
                print('Input protocol: label-neutral raw CC+ dimer sequences; feature/KDE fit within CV folds.',flush=True)
            else:
                manifest=args.data.with_name(args.data.name+'.provenance.json')
                if manifest.is_file():
                    provenance=json.loads(manifest.read_text())
                    if provenance.get('label_dependent_trimming') and not args.allow_label_trimmed_tsv:
                        raise ValueError('TSV was prepared using orientation-label-dependent trimming. '
                                         'Use the original CC+ directory with train, or label-neutral prepare. '
                                         'For historical exploratory runs only, pass --allow-label-trimmed-tsv.')
                    print('Input TSV provenance: '+str(provenance.get('protocol','unknown')),flush=True)
                else:
                    print('WARNING: TSV preprocessing provenance not verified; avoid legacy label-trimmed TSV for leak-safe claims.',file=sys.stderr)
                if args.allow_label_trimmed_tsv:
                    print('WARNING: label-trimmed input allowed for exploratory work; validation is NOT label-neutral.',file=sys.stderr)
            if args.groups=='none' and not args.no_cv:
                print('WARNING: ungrouped CV can split related structures; prefer --groups sequence.',file=sys.stderr)
            if args.groups=='sequence':
                from dataclasses import replace
                clusters=cluster_dimers(records,identity=args.identity,
                      coverage=args.coverage,min_aligned=args.min_aligned)
                args.out.mkdir(parents=True,exist_ok=True)
                (args.out/'sequence_clustering.json').write_text(json.dumps(clusters.summary,indent=2)+'\n')
                # Group field controls CV; original PDB remains reconstructable
                # from IDs and is recorded in the training manifest.
                records=[replace(d,group=g) for d,g in zip(records,clusters.ids)]
                print(f"Sequence clusters: {clusters.summary['n_clusters']} "
                      f"(largest={clusters.summary['largest_cluster']}); "
                      f"criterion={args.identity:.0%} ungapped identity",flush=True)
            y=Counter(r.label for r in records)
            print(f'Training data: {len(records)} dimers; parallel={y[1]}, antiparallel={y[-1]}',flush=True)
            model,report=train_model(records,args.out,trees=args.trees,seed=args.seed,
                        folds=args.folds,group_by=args.groups,jobs=args.jobs,
                        cv=not args.no_cv,source=('label-neutral-ccplus::' if args.data.is_dir() else 'user-tsv::')+str(args.data))
            print(f'Saved model to {args.out / "coconut_model.joblib"}')
            if report: print('Out-of-fold metrics:\n'+json.dumps(report['overall'],indent=2))
        elif args.command=='evaluate':
            model=load_model(args.model);data=_dataset(args.data)
            overlap=check_external_overlap(args.model,data)
            if (overlap['same_ids'] or overlap['same_groups']) and not args.allow_overlap:
                raise ValueError(f"Test data overlaps training: {len(overlap['same_ids'])} IDs "
                                 f"and {len(overlap['same_groups'])} groups. "
                                 "Use independent data or --allow-overlap for debugging")
            scores=evaluate_model(model,data)
            scores['training_overlap_check']=(overlap if args.allow_overlap else
                {'manifest_found':overlap['manifest_found'],'same_ids':[], 'same_groups':[]})
            print(json.dumps(scores,indent=2))
            if args.out:args.out.write_text(json.dumps(scores,indent=2)+'\n')
        elif args.command=='predict':
            model=load_model(args.model)
            print(json.dumps(predict_pair(model,args.seq1,args.hep1,args.seq2,args.hep2,
                    ambiguity=args.ambiguity),indent=2))
        elif args.command=='scan':
            model=load_model(args.model)
            data1=load_pcoil(args.pcoil1,cutoff=args.cutoff)
            data2=load_pcoil(args.pcoil2,cutoff=args.cutoff)
            rows=scan_alignments(model,data1,data2,window=args.window,
                      max_candidates=args.max_candidates,
                      top=(2*args.max_candidates if args.chain else args.top))
            if args.chain:rows=chain_alignments(rows,orientation=args.chain)
            if args.out:
                write_alignment_tsv(rows,args.out)
                print(f'Saved {len(rows)} candidate segments to {args.out}')
            for row in rows[:10]:
                print(f"{row['orientation']:12s} {row['start1']:5d}-{row['end1']:<5d} "
                      f"{row['start2']:5d}-{row['end2']:<5d} {row['score']:.3f}")
            if not rows:print('No valid candidate windows; check Paircoil annotations')
        elif args.command=='importance':
            model=load_model(args.model);data=_dataset(args.data)
            overlap=check_external_overlap(args.model,data)
            if overlap['same_ids'] or overlap['same_groups']:
                raise ValueError('Feature importance must use independent labeled records; '
                                 f"found {len(overlap['same_ids'])} same IDs and "
                                 f"{len(overlap['same_groups'])} same groups")
            if not overlap['manifest_found']:
                print('Warning: no training index: independence cannot be checked',file=sys.stderr)
            scores=independent_permutation_importance(model,data,repeats=args.repeats,
                                                       n_jobs=args.jobs)
            args.out.parent.mkdir(parents=True,exist_ok=True)
            write_importance_tsv(scores,args.out)
            print(f'Wrote feature importances to {args.out}')
            for item in scores[:args.top]:
                print(f"{item['feature']:20s} {item['balanced_accuracy_drop_mean']:8.4f} "+
                      f"± {item['balanced_accuracy_drop_sd']:.4f}")
        elif args.command=='rmsd':
            print(json.dumps(compare_pdb_ca(args.reference,args.model,
                 reference_chain=args.reference_chain,model_chain=args.model_chain,
                 by_order=args.by_order),indent=2))
        elif args.command=='build':
            params=(CoiledCoilParameters.from_legacy_par(args.parameters)
                    if args.parameters else CoiledCoilParameters(strands=args.strands,register=args.register,
                                 radius_major=6.3 if args.strands==3 else 4.8))
            if not args.sequences and not args.sequence:
                raise ValueError('Specify --sequence or --sequences')
            seqs=([a.strip().upper() for a in args.sequences.split(',')]
                  if args.sequences else [args.sequence.upper()]*params.strands)
            xyz=build_ca_model(seqs,params)
            args.out.parent.mkdir(parents=True,exist_ok=True)
            write_ca_pdb(args.out,seqs,xyz)
            print(f'Wrote {params.strands}-stranded C-alpha-only PDB: {args.out}')
    except (ValueError,FileNotFoundError) as e:
        p.exit(2,f'COCONUT error: {e}\n')

if __name__=='__main__': main()
