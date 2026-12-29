import { useEffect, useRef } from 'react';
import {
  renderAfSpectrum,
  renderAncestryComparison,
  renderClinvarOverlayTrack,
  renderConsequenceBar,
  renderDensityBrush,
  renderExonTrack,
  renderGenotypeCanvas,
  renderParsedInfoTable,
  renderVariantLollipop,
} from './svg-renderers.js';
import type { AfBucketId, GeneModel, ImpactCategory, VisualVariant } from './types.js';
import type { PaletteMode } from './paper-tools.js';

export function VariantLollipopTrack(props: {
  variants: VisualVariant[];
  regionStart: number;
  regionEnd: number;
  selectedPos?: number | null;
  height?: number;
  palette?: PaletteMode;
  onSelectVariant?: (v: VisualVariant) => void;
  onBrushRange?: (start: number, end: number) => void;
}) {
  const ref = useRef<HTMLDivElement | null>(null);
  const onSelectRef = useRef(props.onSelectVariant);
  const onBrushRef = useRef(props.onBrushRange);
  onSelectRef.current = props.onSelectVariant;
  onBrushRef.current = props.onBrushRange;
  const hasBrush = Boolean(props.onBrushRange);

  useEffect(() => {
    if (!ref.current) return;
    renderVariantLollipop(ref.current, {
      variants: props.variants,
      regionStart: props.regionStart,
      regionEnd: props.regionEnd,
      selectedPos: props.selectedPos,
      height: props.height,
      palette: props.palette,
      onSelectVariant: (v) => onSelectRef.current?.(v),
      onBrushRange: hasBrush ? (s, e) => onBrushRef.current?.(s, e) : undefined,
    });
  }, [props.variants, props.regionStart, props.regionEnd, props.selectedPos, props.height, props.palette, hasBrush]);
  return <div ref={ref} style={{ width: '100%' }} />;
}

export function GeneExonTrack(props: {
  gene: GeneModel;
  regionStart: number;
  regionEnd: number;
  height?: number;
  onSelectExon?: (start: number, end: number, exonNumber: number) => void;
}) {
  const ref = useRef<HTMLDivElement | null>(null);
  const onSelectExonRef = useRef(props.onSelectExon);
  onSelectExonRef.current = props.onSelectExon;
  const hasSelectExon = Boolean(props.onSelectExon);

  useEffect(() => {
    if (!ref.current) return;
    renderExonTrack(ref.current, {
      gene: props.gene,
      regionStart: props.regionStart,
      regionEnd: props.regionEnd,
      height: props.height,
      onSelectExon: hasSelectExon ? (s, e, n) => onSelectExonRef.current?.(s, e, n) : undefined,
    });
  }, [props.gene, props.regionStart, props.regionEnd, props.height, hasSelectExon]);
  return <div ref={ref} style={{ width: '100%' }} />;
}

export function ClinvarOverlayTrack(props: {
  variants: VisualVariant[];
  regionStart: number;
  regionEnd: number;
  height?: number;
  onSelectVariant?: (v: VisualVariant) => void;
}) {
  const ref = useRef<HTMLDivElement | null>(null);
  useEffect(() => {
    if (!ref.current) return;
    renderClinvarOverlayTrack(ref.current, props);
  }, [props.variants, props.regionStart, props.regionEnd, props.height, props.onSelectVariant]);
  return <div ref={ref} style={{ width: '100%' }} />;
}

export function VariantDensityBrush(props: {
  variants: VisualVariant[];
  regionStart: number;
  regionEnd: number;
  height?: number;
  onBrushRange?: (start: number, end: number) => void;
}) {
  const ref = useRef<HTMLDivElement | null>(null);
  useEffect(() => {
    if (!ref.current) return;
    renderDensityBrush(ref.current, props);
  }, [props.variants, props.regionStart, props.regionEnd, props.height, props.onBrushRange]);
  return <div ref={ref} style={{ width: '100%' }} />;
}

export function AlleleFrequencySpectrum(props: {
  variants: VisualVariant[];
  activeBucket: AfBucketId;
  onSelectBucket?: (bucket: AfBucketId) => void;
}) {
  const ref = useRef<HTMLDivElement | null>(null);
  const onSelectRef = useRef(props.onSelectBucket);
  onSelectRef.current = props.onSelectBucket;
  useEffect(() => {
    if (!ref.current) return;
    renderAfSpectrum(ref.current, {
      variants: props.variants,
      activeBucket: props.activeBucket,
      onSelectBucket: (b) => onSelectRef.current?.(b),
    });
  }, [props.variants, props.activeBucket]);
  return <div ref={ref} style={{ width: '100%' }} />;
}

export function ConsequenceBreakdownBar(props: {
  variants: VisualVariant[];
  activeCategory: ImpactCategory | 'all';
  palette?: PaletteMode;
  onSelectCategory?: (cat: ImpactCategory | 'all') => void;
}) {
  const ref = useRef<HTMLDivElement | null>(null);
  const onSelectRef = useRef(props.onSelectCategory);
  onSelectRef.current = props.onSelectCategory;
  useEffect(() => {
    if (!ref.current) return;
    renderConsequenceBar(ref.current, {
      variants: props.variants,
      activeCategory: props.activeCategory,
      palette: props.palette,
      onSelectCategory: (c) => onSelectRef.current?.(c),
    });
  }, [props.variants, props.activeCategory, props.palette]);
  return <div ref={ref} style={{ width: '100%' }} />;
}

export function AncestryComparisonChart(props: { variant: VisualVariant }) {
  const ref = useRef<HTMLDivElement | null>(null);
  useEffect(() => {
    if (!ref.current) return;
    renderAncestryComparison(ref.current, props.variant);
  }, [props.variant]);
  return <div ref={ref} style={{ width: '100%' }} />;
}

export function GenotypeHaplotypeStrip(props: {
  contig: string;
  pos: number;
  gtStrings: string[];
  sampleNames: string[];
  sortByGenotype?: boolean;
}) {
  const ref = useRef<HTMLDivElement | null>(null);
  useEffect(() => {
    if (!ref.current) return;
    renderGenotypeCanvas(ref.current, props);
  }, [props.contig, props.pos, props.gtStrings, props.sampleNames, props.sortByGenotype]);
  return <div ref={ref} style={{ width: '100%' }} />;
}

export function ParsedInfoPanel(props: { rawInfo: string }) {
  const ref = useRef<HTMLDivElement | null>(null);
  useEffect(() => {
    if (!ref.current) return;
    renderParsedInfoTable(ref.current, props.rawInfo);
  }, [props.rawInfo]);
  return <div ref={ref} style={{ width: '100%' }} />;
}
