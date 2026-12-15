import { Box, Button, Stack, Typography } from '@mui/material';
import { ReactNode, useMemo } from 'react';
import { BoxGrid } from '../../../elements/boxGrid/BoxGrid';
import { BoxPlace } from '../../../elements/boxGrid/BoxPlace';
import { ProjectObj } from '../../../objects/ProjectObj';
import { WorkflowDesc } from '../../../shared/types';
import { getWorkflowBlock } from '../../../shared/workflow';
import { useProjectStore } from '../../../stores/useProjectStore';
import { AppletDesc } from '../appletDocs';
import { APPLET_GRID_COLS, APPLET_ROW_HEIGHT, AppletItemKind, AppletLayout, AppletLayoutItem, AppletTextSize } from './AppletLayout';
import { AppletLayoutAddMenu } from './AppletLayoutAddMenu';
import { AppletLayoutBox } from './AppletLayoutBox';
import { AppletInertParamRow } from './AppletInertParamRow';
import { AppletTextItemEditor } from './AppletTextItemEditor';
import { AppletTextSizeChoice } from './AppletTextSizeChoice';
import {
  hiddenItems,
  itemLabel,
  layoutForWorkflow,
  paramLeafOf,
  shownPlaces,
  withItemRemoved,
  withItemRestored,
  withLabel,
  withNewText,
  withPlaces,
  withText,
} from './appletLayouts';

// Where the author arranges the applet page, inside the applet document view.
export const AppletLayoutEditor = ({
  appletDesc,
  setAppletDesc,
}: {
  appletDesc: AppletDesc,
  setAppletDesc: (desc: AppletDesc) => void,
}) => {
  const currProject = useProjectStore(state => state.currProject);
  const workflowDocId = appletDesc.workflowDocId;

  const workflowDesc = useMemo(() => {
    if (!currProject || !workflowDocId) {
      return undefined;
    }
    const workflowDoc = new ProjectObj(currProject).allDocuments.find(d => d.docid === workflowDocId);
    return workflowDoc?.data.desc as WorkflowDesc | undefined;
  }, [currProject, workflowDocId]);
  const block = getWorkflowBlock(workflowDesc?.workflow);
  const savedLayout = appletDesc.layout;
  const layout = useMemo(() => {
    return layoutForWorkflow(savedLayout, block);
  }, [savedLayout, block]);
  const boxes = useMemo(() => {
    return shownPlaces(layout);
  }, [layout]);
  const hiddenChoices = hiddenItems(layout).map(item => {
    return { id: item.id, label: itemLabel(item, block) };
  });

  // Writes only a real change, so a no-op never marks the document as edited.
  const change = (next: AppletLayout) => {
    if (JSON.stringify(next) !== JSON.stringify(layout)) {
      setAppletDesc({ ...appletDesc, layout: next });
    }
  };

  const resetLayout = () => {
    const rest = { ...appletDesc };
    delete rest.layout;
    setAppletDesc(rest);
  };

  const renderContent = (item: AppletLayoutItem) => {
    if (item.kind === AppletItemKind.Title) {
      return <Typography variant="h4">{appletDesc.datasourceName}</Typography>;
    }
    if (item.kind === AppletItemKind.Text) {
      const size = item.size ?? AppletTextSize.Normal;
      return (
        <AppletTextItemEditor
          text={item.text ?? ''}
          size={size}
          setText={text => change(withText(layout, item.id, text, size))}
        />
      );
    }
    const leaf = paramLeafOf(block, item.nodeName ?? '', item.path ?? '');
    if (!leaf) {
      return null;
    }
    return (
      <AppletInertParamRow
        ownName={leaf.label}
        label={item.label ?? ''}
        setLabel={label => change(withLabel(layout, item.id, label))}
        value={leaf.value}
      />
    );
  };

  const renderBox = (id: string) => {
    const item = layout.items.find(candidate => candidate.id === id);
    if (!item) {
      return null;
    }
    let removeTitle = 'Hide';
    let tools: ReactNode = null;
    if (item.kind === AppletItemKind.Text) {
      removeTitle = 'Remove';
      tools = (
        <AppletTextSizeChoice
          size={item.size ?? AppletTextSize.Normal}
          setSize={size => change(withText(layout, item.id, item.text ?? '', size))}
        />
      );
    }
    return (
      <Box data-testid={`applet-item-${item.id}`} sx={{ height: '100%' }}>
        <AppletLayoutBox removeTitle={removeTitle} onRemove={() => change(withItemRemoved(layout, item.id))} tools={tools}>
          {renderContent(item)}
        </AppletLayoutBox>
      </Box>
    );
  };

  return (
    <Box sx={{ mt: 2 }}>
      <Stack direction="row" spacing={1} alignItems="center">
        <Typography variant="subtitle1">Applet layout</Typography>
        <AppletLayoutAddMenu
          hiddenChoices={hiddenChoices}
          onAddText={() => change(withNewText(layout))}
          onRestore={id => change(withItemRestored(layout, id))}
        />
        <Button size="small" onClick={resetLayout} disabled={!savedLayout}>
          Reset layout
        </Button>
      </Stack>
      {!workflowDesc && <Typography color="text.secondary">The workflow was not found</Typography>}
      {workflowDesc && (
        <BoxGrid
          boxes={boxes}
          editable
          onPlaces={(places: BoxPlace[]) => change(withPlaces(layout, places))}
          renderBox={renderBox}
          cols={APPLET_GRID_COLS}
          rowHeight={APPLET_ROW_HEIGHT}
        />
      )}
    </Box>
  );
};
