import { BoxPlace } from '../BoxPlace';

export enum DemoBoxKind {
  Title = 'title',
  Field = 'field',
  Text = 'text',
  Tall = 'tall',
}

export interface DemoBoxInfo {
  kind: DemoBoxKind,
  label: string,
}

export const demoInfo: { [key: string]: DemoBoxInfo } = {
  title: { kind: DemoBoxKind.Title, label: 'Wind run setup' },
  speed: { kind: DemoBoxKind.Field, label: 'Wind speed' },
  direction: { kind: DemoBoxKind.Field, label: 'Wind direction' },
  height: { kind: DemoBoxKind.Field, label: 'Height' },
  station: { kind: DemoBoxKind.Field, label: 'Station' },
  note: { kind: DemoBoxKind.Text, label: 'Drag a box onto a full row and the row shares its width.' },
  notes: { kind: DemoBoxKind.Tall, label: 'Notes' },
  footer: { kind: DemoBoxKind.Text, label: 'Use the corner handle to resize a box.' },
};

export const demoStartPlaces: BoxPlace[] = [
  { id: 'title', x: 0, y: 0, w: 12, h: 1 },
  { id: 'speed', x: 0, y: 1, w: 6, h: 1 },
  { id: 'direction', x: 6, y: 1, w: 6, h: 1 },
  { id: 'height', x: 0, y: 2, w: 6, h: 1 },
  { id: 'station', x: 6, y: 2, w: 6, h: 1 },
  { id: 'note', x: 0, y: 3, w: 8, h: 1 },
  { id: 'notes', x: 8, y: 3, w: 4, h: 3 },
  { id: 'footer', x: 0, y: 6, w: 12, h: 1 },
];
