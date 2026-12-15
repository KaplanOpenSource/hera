import { BoxPlace } from '../../../elements/boxGrid/BoxPlace';

// What one box of the applet layout shows.
export enum AppletItemKind {
  Title = 'title',
  Param = 'param',
  Text = 'text',
}

// How big a text box writes its text.
export enum AppletTextSize {
  Small = 'small',
  Normal = 'normal',
  Heading = 'heading',
}

// The grid has this many columns.
export const APPLET_GRID_COLS = 12;

// The height of one grid row, in pixels.
export const APPLET_ROW_HEIGHT = 48;

// One box of the layout: the title, one parameter value or a text.
export interface AppletLayoutItem extends BoxPlace {
  kind: AppletItemKind;
  // True when the author took the title or a parameter off the page.
  hidden?: boolean;
  // For a parameter: the general.Parameters node and the value's path in it.
  nodeName?: string;
  path?: string;
  // For a parameter: the author's label, shown instead of the parameter's own name.
  label?: string;
  // For a text.
  text?: string;
  size?: AppletTextSize;
}

// The arrangement of the applet page, kept at desc.layout of the applet document.
export interface AppletLayout {
  items: AppletLayoutItem[];
}
