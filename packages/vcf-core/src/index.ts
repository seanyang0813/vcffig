export { openVcfByteStream } from './bgzf.js';

export {
  AF_BUCKETS,
  CATEGORY_META,
  CANONICAL_GENES,
  classifyVariant,
  exportVariantsToCsv,
  filterVisualVariants,
  parseVcfInfo,
  type AfBucketId,
  type GeneModel,
  type ImpactCategory,
  type ParsedInfoGroups,
  type VariantSource,
  type VariantSourceResult,
  type VisualVariant,
} from './types.js';

export {
  detectAssemblyFromHeader,
  isTrustedHuggingFaceUrl,
  parseLocalVcfFile,
  parseVcfLineToVisualVariant,
  type ContigSummary,
  type DetectedAssembly,
  type LocalVcfParseResult,
} from './local-vcf.js';

export {
  renderAfSpectrum,
  renderAncestryComparison,
  renderClinvarOverlayTrack,
  renderConsequenceBar,
  renderDensityBrush,
  renderExonTrack,
  renderGenotypeCanvas,
  renderParsedInfoTable,
  renderVariantLollipop,
  type AfSpectrumOptions,
  type ClinvarOverlayOptions,
  type ConsequenceBarOptions,
  type DensityOptions,
  type ExonTrackOptions,
  type GenotypeCanvasOptions,
  type LollipopOptions,
} from './svg-renderers.js';

export {
  computeNmdEscapeIntervals,
  exportGenotypeSvg,
  exportPublicationSvg,
  exportVariantsToVcf,
  getCategoryColor,
  parseGff3GeneModels,
  splitExonUtrCds,
  type OzlFigureView,
  type OzlViewsConfig,
  type PaletteMode,
  type PublicationSvgOptions,
} from './paper-tools.js';
