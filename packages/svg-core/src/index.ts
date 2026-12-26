export {
  contigsMatch,
  normalizeContigName,
  parseRegionString,
  validateFigureSpec,
} from './spec.js';
export type {
  AssemblyId,
  CanonicalGeneModel,
  CoreVariant,
  FigureFiltersSpec,
  FigureLayoutSpec,
  FigureSpec,
  GenomicRegionSpec,
  IntronScaleMode,
  PlotMode,
  RenderFigureResult,
  RenderReport,
  ValidationResult,
  VariantConsequenceCategory,
  WidthMmPreset,
} from './spec.js';
export { BUILTIN_GENE_INDEX } from './gene-data.js';
export {
  findGeneOverlappingRegion,
  listBuiltinGenes,
  lookupCanonicalGene,
  parseGff3Genes,
  suggestSimilarGenes,
} from './genes.js';
export {
  OKABE_ITO_PALETTE,
  classifyCoreVariant,
  renderFigureSvg,
  resolveSpecRegionAndGene,
} from './render.js';
export type { RenderFigureOptions } from './render.js';
