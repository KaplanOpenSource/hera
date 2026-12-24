import { describe, it, expect, beforeEach, afterEach } from 'vitest';
import { cleanup, fireEvent, screen } from '@testing-library/react';
import { AppletItemKind, AppletLayout, AppletTextSize } from '../src/components/applet/layout/AppletLayout';
import { box, closeProject, lastLayout, openProject, PARAM_ID, renderEditor } from './helpers/appletLayoutEditor';
import { keepEmotionCss } from './helpers/emotionCss';

// This file checks the mouse pointer, so it needs the CSS.
keepEmotionCss();

// jsdom does not pass cursor down to children, so this reads it from the words' wrapper.
const cursorOver = (words: HTMLElement) => {
  return getComputedStyle(words.parentElement as HTMLElement).cursor;
};

const paramOf = (layout: AppletLayout) => {
  return layout.items.find(item => item.id === PARAM_ID);
};

beforeEach(() => {
  openProject();
});

afterEach(() => {
  cleanup();
  closeProject();
});

describe('AppletLayoutEditor parameter labels', () => {
  it('types a label in place after a click on the own name, and shows it after blur', () => {
    const onWrite = renderEditor();

    fireEvent.mouseDown(box(PARAM_ID).getByText('O Fversion'));
    fireEvent.click(box(PARAM_ID).getByText('O Fversion'));
    const input = box(PARAM_ID).getByRole('textbox', { name: 'Label' });
    expect(document.activeElement).toBe(input);
    expect(onWrite).not.toHaveBeenCalled();

    fireEvent.change(input, { target: { value: 'Solver version' } });
    expect(paramOf(lastLayout(onWrite))?.label).toBe('Solver version');

    fireEvent.blur(input);
    expect(box(PARAM_ID).queryByRole('textbox', { name: 'Label' })).toBeNull();
    expect(box(PARAM_ID).getByText('Solver version')).toBeTruthy();
    expect(box(PARAM_ID).getByRole('group', { name: 'Solver version' })).toBeTruthy();
  });

  it('brings the own name back when the label is cleared', () => {
    const onWrite = renderEditor({
      items: [{ id: PARAM_ID, kind: AppletItemKind.Param, nodeName: 'Parameters', path: 'OFversion', label: 'Mine', x: 0, y: 0, w: 12, h: 1 }],
    });

    fireEvent.click(box(PARAM_ID).getByText('Mine'));
    const input = box(PARAM_ID).getByRole('textbox', { name: 'Label' }) as HTMLInputElement;
    expect(input.value).toBe('Mine');
    fireEvent.change(input, { target: { value: '' } });

    expect(paramOf(lastLayout(onWrite))).not.toHaveProperty('label');
    expect(input.placeholder).toBe('O Fversion');
    fireEvent.blur(input);
    expect(box(PARAM_ID).getByText('O Fversion')).toBeTruthy();
  });

  it('does not start typing the label after a press that moved', () => {
    renderEditor();
    const words = box(PARAM_ID).getByText('O Fversion');

    fireEvent.mouseDown(words, { clientX: 10, clientY: 10 });
    fireEvent.click(words, { clientX: 60, clientY: 10 });

    expect(box(PARAM_ID).queryByRole('textbox', { name: 'Label' })).toBeNull();
  });

  it('keeps the value out of reach while the label can be typed', () => {
    renderEditor();
    const value = box(PARAM_ID).getByDisplayValue('of10');

    expect(value.closest('[inert]')).toBeTruthy();
    expect(box(PARAM_ID).getByText('O Fversion').closest('[inert]')).toBeNull();
  });
});

describe('AppletLayoutEditor caret pointer', () => {
  it('shows a text caret over the label words and over a text', () => {
    renderEditor();

    expect(cursorOver(box(PARAM_ID).getByText('O Fversion'))).toBe('text');
    expect(cursorOver(box('heading:Parameters').getByText('Parameters'))).toBe('text');
  });

  it('shows a text caret over the grey placeholder of an empty text', () => {
    renderEditor({
      items: [{ id: 't1', kind: AppletItemKind.Text, text: '', size: AppletTextSize.Normal, x: 0, y: 0, w: 12, h: 1 }],
    });

    expect(cursorOver(box('t1').getByText('Text'))).toBe('text');
  });

  it('keeps the move pointer on the rest of the box', () => {
    renderEditor();
    const frame = screen.getByTestId(`applet-item-${PARAM_ID}`).firstElementChild as HTMLElement;

    expect(getComputedStyle(frame).cursor).toBe('move');
  });
});
